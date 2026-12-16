#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
BRIAREUS -- gene-centric protein-guided assembler via tBLASTn (v2A)
====================================================================

Purpose
-------
Replaces ``briareus_assemble_one_localref_dpmsa_v3.py`` when nucleotide
remapping against a distant reference loses valid reads. In this version,
the position of each read is decided by the actual tBLASTn traceback (anchor
CDS protein query versus nucleotide reads), not by BWA nor by read-read
overlap.

Core characteristics
---------------------
* Generic: contains no gene-specific rule for VP35, QLP, or any other gene.
* The anchor CDS is chosen via ``--anchor-id`` within ``--msa``.
* Runs tBLASTn internally with qseq/sseq/sframe/btop, or accepts a
  pre-existing enriched TSV via ``--traceback-tsv`` for audit/repeatability.
* Uses only ONE HSP per read: the one with the highest bitscore.
  - Secondary HSPs are logged in ``discarded_secondary_hsps.tsv``.
  - Maximum ties at distinct positions make the read ambiguous and exclude
    it from the main consensus (``ambiguous_hsps.tsv``).
* Rebuilds the stack in nucleotides, codon by codon, from the translated
  alignment; computes DP and AD directly from that stack.
* Preserves the essential output names from the old assembler to maintain
  compatibility with:
    - briareus_refine_allelic_from_outputs.py
    - briareus_single_site_possible_allelic_variants_v4.py
* In compatible outputs, coordinates remain stable across DP1/DP3/DP7:
  accepted insertions reserve columns in every DP (N when insufficient),
  and accepted deletions are masked as N.
* In parallel, writes ``*_indelaware.fasta`` with indels biologically
  applied at each DP threshold.

Minimum input
-------------
* ``CDS_aligned.fasta``: codon-aware NT multiple alignment, length a
  multiple of three; the anchor must be one of the headers.
* ``*_hits_nt.fasta``: NT reads already recruited for the gene.
* ``--anchor-id``: exact ID of the anchor CDS present in the MSA.

Typical usage
-------------
python3 briareus_assemble_tblastn_guided_v2A.py \\
  --msa CDS_aligned.fasta \\
  --anchor-id MH431032.1 \\
  --hits SRR31209140_VP35_Myotis_albescens_hits_nt.fasta \\
  --dp-thresholds 1,3,7 \\
  --threads 8 \\
  --outdir tblastn_guided_v2A_out

External dependency
--------------------
* ``tblastn`` from BLAST+ when ``--traceback-tsv`` is not provided.
* ``bgzip`` and ``tabix`` are optional; if absent, the .gz VCFs remain
  usable by the downstream scripts, just without a .tbi index.

Methodological note
--------------------
The MSA is used to project positions onto a comparable axis and to display
the reads; it does not impose bases on the consensus. The final sequence
comes only from the reads accepted in the tBLASTn-guided stacking.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import math
import re
import shutil
import subprocess
import sys
from collections import Counter, OrderedDict, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import DefaultDict, Dict, Iterable, Iterator, List, Optional, Sequence, Set, Tuple, Union


# ---------------------------------------------------------------------------
# Constants and sequence utilities
# ---------------------------------------------------------------------------

CODON_TABLE = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','TCT':'S','TCC':'S','TCA':'S','TCG':'S',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','TGT':'C','TGC':'C','TGA':'*','TGG':'W',
    'CTT':'L','CTC':'L','CTA':'L','CTG':'L','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'CAT':'H','CAC':'H','CAA':'Q','CAG':'Q','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'ATT':'I','ATC':'I','ATA':'M','ATG':'M',  # ATA fixed below after the dict
    'ACT':'T','ACC':'T','ACA':'T','ACG':'T','AAT':'N','AAC':'N','AAA':'K','AAG':'K',
    'AGT':'S','AGC':'S','AGA':'R','AGG':'R','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
    'GCT':'A','GCC':'A','GCA':'A','GCG':'A','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
    'GGT':'G','GGC':'G','GGA':'G','GGG':'G',
}
CODON_TABLE['ATA'] = 'I'
CODON_TABLE['ATT'] = 'I'
CODON_TABLE['ATC'] = 'I'

IUPAC_PAIR = {
    frozenset(['A', 'G']): 'R',
    frozenset(['C', 'T']): 'Y',
    frozenset(['G', 'C']): 'S',
    frozenset(['A', 'T']): 'W',
    frozenset(['G', 'T']): 'K',
    frozenset(['A', 'C']): 'M',
}

DNA_BASES = set('ACGT')
AxisKey = Tuple[str, int, int]  # ('msa', original_col0, 0) or ('dyn', anchor_nt, offset0)


def sanitize_nt(seq: str, keep_gaps: bool = True) -> str:
    seq = seq.upper().replace('U', 'T')
    pattern = r'[^A-Z-]' if keep_gaps else r'[^A-Z]'
    seq = re.sub(pattern, '', seq)
    return seq if keep_gaps else seq.replace('-', '')


def revcomp(seq: str) -> str:
    table = str.maketrans('ACGTRYMKBDHVN', 'TGCAYRKMVHDBN')
    return sanitize_nt(seq, keep_gaps=False).translate(table)[::-1]


def wrap_fasta(seq: str, width: int = 90) -> str:
    return '\n'.join(seq[i:i + width] for i in range(0, len(seq), width))


def read_fasta(path: Path, keep_gaps: bool = True) -> 'OrderedDict[str, str]':
    seqs: 'OrderedDict[str, str]' = OrderedDict()
    name: Optional[str] = None
    chunks: List[str] = []
    with path.open('r', encoding='utf-8', errors='replace') as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith('>'):
                if name is not None:
                    seqs[name] = sanitize_nt(''.join(chunks), keep_gaps=keep_gaps)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        seqs[name] = sanitize_nt(''.join(chunks), keep_gaps=keep_gaps)
    if not seqs:
        raise ValueError(f'Empty FASTA: {path}')
    return seqs


def write_fasta(path: Path, records: Iterable[Tuple[str, str]], width: int = 90) -> None:
    with path.open('w', encoding='utf-8') as out:
        for name, seq in records:
            out.write(f'>{name}\n{wrap_fasta(seq, width)}\n')


def translate_codon(codon: str) -> str:
    codon = codon.upper()
    if codon == '---':
        return '-'
    if len(codon) != 3 or any(ch not in DNA_BASES for ch in codon):
        return 'X'
    return CODON_TABLE.get(codon, 'X')


def translate_ungapped_nt(nt: str) -> str:
    nt = sanitize_nt(nt, keep_gaps=False)
    return ''.join(translate_codon(nt[i:i + 3]) for i in range(0, len(nt) - 2, 3))


def translate_aligned_nt(nt: str) -> str:
    if len(nt) % 3 != 0:
        raise ValueError(f'NT alignment not divisible by 3: len={len(nt)}')
    return ''.join(translate_codon(nt[i:i + 3]) for i in range(0, len(nt), 3))


def majority_base(counts: Counter, reference_base: Optional[str] = None) -> str:
    valid = {b: n for b, n in counts.items() if b in DNA_BASES and n > 0}
    if not valid:
        return 'N'
    best = max(valid.values())
    tied = sorted([b for b, n in valid.items() if n == best])
    if reference_base in tied:
        return str(reference_base)
    if len(tied) > 1:
        return 'N'
    return tied[0]


def iupac_base(counts: Counter, reference_base: Optional[str] = None) -> str:
    valid = {b: n for b, n in counts.items() if b in DNA_BASES and n > 0}
    if not valid:
        return 'N'
    ranked = sorted(valid.items(), key=lambda kv: (-kv[1], kv[0]))
    if len(ranked) == 1:
        return ranked[0][0]
    # The downstream refiner conservatively decides on allelic ambiguity.
    # Here we only represent simple biallelic mixtures; larger mixtures become N.
    if len(ranked) == 2:
        return IUPAC_PAIR.get(frozenset([ranked[0][0], ranked[1][0]]), 'N')
    return 'N'


def count_fasta_records(path: Path) -> int:
    with path.open('r', encoding='utf-8', errors='replace') as handle:
        return sum(1 for line in handle if line.startswith('>'))


def parse_dp_list(value: str) -> List[int]:
    try:
        dps = sorted({int(x.strip()) for x in value.split(',') if x.strip()})
    except ValueError as exc:
        raise ValueError('--dp-thresholds must contain integers separated by commas, e.g.: 1,3,7') from exc
    if not dps or any(x < 1 for x in dps):
        raise ValueError('--dp-thresholds must contain positive integers.')
    return dps


def run_command(cmd: Sequence[str], log_path: Path) -> None:
    cmd_str = ' '.join(str(x) for x in cmd)
    with log_path.open('a', encoding='utf-8') as log:
        log.write(f'[CMD] {cmd_str}\n')
        log.flush()
        proc = subprocess.run(list(cmd), stdout=log, stderr=subprocess.STDOUT, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f'Command failed (exit={proc.returncode}): {cmd_str}. See {log_path}.')


# ---------------------------------------------------------------------------
# MSA / anchor / coordinate axis
# ---------------------------------------------------------------------------

@dataclass
class AnchorInfo:
    anchor_id: str
    msa_seqs: 'OrderedDict[str, str]'
    anchor_aligned_nt: str
    anchor_nt: str
    anchor_aa: str
    msa_len: int
    refpos_to_msa_col: Dict[int, int]            # ref NT 1-based -> MSA col 0-based
    qaa_to_ref_start: Dict[int, int]             # AA 1-based -> first ref NT 1-based
    qaa_to_msa_cols: Dict[int, Tuple[int, int, int]]


def load_anchor_from_msa(msa_path: Path, anchor_id: str) -> AnchorInfo:
    msa = read_fasta(msa_path, keep_gaps=True)
    if anchor_id not in msa:
        available = '\n  '.join(msa.keys())
        raise ValueError(
            f"anchor-id '{anchor_id}' not found in {msa_path}.\n"
            f'Available IDs:\n  {available}'
        )
    lengths = {len(seq) for seq in msa.values()}
    if len(lengths) != 1:
        raise ValueError(f'Invalid MSA: sequences with different lengths in {msa_path}.')
    msa_len = next(iter(lengths))
    if msa_len % 3 != 0:
        raise ValueError(f'MSA is not codon-aware: length {msa_len} is not a multiple of 3.')

    for sid, seq in msa.items():
        for i in range(0, msa_len, 3):
            codon = seq[i:i + 3]
            if '-' in codon and codon != '---':
                raise ValueError(
                    f'MSA is not codon-aware: {sid} has a partial gap in the codon at columns {i+1}-{i+3}: {codon}'
                )

    anchor_aln = msa[anchor_id]
    anchor_nt = anchor_aln.replace('-', '')
    if len(anchor_nt) % 3 != 0:
        raise ValueError(f'Ungapped anchor CDS is not a multiple of 3: {anchor_id}, len={len(anchor_nt)}.')
    anchor_aa = translate_ungapped_nt(anchor_nt)

    refpos_to_col: Dict[int, int] = {}
    refpos = 0
    qaa_to_ref_start: Dict[int, int] = {}
    qaa_to_cols: Dict[int, Tuple[int, int, int]] = {}
    qpos = 0
    for col in range(0, msa_len, 3):
        codon = anchor_aln[col:col + 3]
        if codon == '---':
            continue
        qpos += 1
        qaa_to_ref_start[qpos] = refpos + 1
        qaa_to_cols[qpos] = (col, col + 1, col + 2)
        for off in range(3):
            refpos += 1
            refpos_to_col[refpos] = col + off

    if qpos != len(anchor_aa):
        raise RuntimeError('Internal error while mapping the anchor to amino acid positions.')

    return AnchorInfo(
        anchor_id=anchor_id,
        msa_seqs=msa,
        anchor_aligned_nt=anchor_aln,
        anchor_nt=anchor_nt,
        anchor_aa=anchor_aa,
        msa_len=msa_len,
        refpos_to_msa_col=refpos_to_col,
        qaa_to_ref_start=qaa_to_ref_start,
        qaa_to_msa_cols=qaa_to_cols,
    )


# ---------------------------------------------------------------------------
# tBLASTn / HSPs
# ---------------------------------------------------------------------------

TRACEBACK_FIELDS = [
    'qseqid', 'sseqid', 'qlen', 'slen', 'pident', 'length', 'mismatch', 'gapopen', 'gaps',
    'qstart', 'qend', 'sstart', 'send', 'sframe', 'evalue', 'bitscore', 'qseq', 'sseq', 'btop'
]


@dataclass
class HSP:
    qseqid: str
    sseqid: str
    qlen: int
    slen: int
    pident: float
    length: int
    mismatch: int
    gapopen: int
    gaps: int
    qstart: int
    qend: int
    sstart: int
    send: int
    sframe: int
    evalue: float
    bitscore: float
    qseq: str
    sseq: str
    btop: str
    line_no: int = 0

    @property
    def placement_signature(self) -> Tuple[int, int, int, int, int, str, str]:
        return (self.qstart, self.qend, self.sstart, self.send, self.sframe, self.qseq, self.sseq)


def run_tblastn(
    anchor_aa_path: Path,
    hits_path: Path,
    output_tsv: Path,
    threads: int,
    evalue: float,
    max_hsps: int,
    seg: str,
    log_path: Path,
) -> None:
    if shutil.which('tblastn') is None:
        raise FileNotFoundError(
            "Could not find 'tblastn' in PATH. Install BLAST+ or run tBLASTn beforehand "
            'with qseq/sseq/sframe/btop and provide the file using --traceback-tsv.'
        )
    n_reads = max(1, count_fasta_records(hits_path))
    outfmt = '6 ' + ' '.join(TRACEBACK_FIELDS)
    cmd = [
        'tblastn', '-query', str(anchor_aa_path), '-subject', str(hits_path),
        '-evalue', str(evalue), '-num_threads', str(threads),
        '-max_target_seqs', str(n_reads), '-max_hsps', str(max_hsps),
        '-seg', seg, '-outfmt', outfmt, '-out', str(output_tsv),
    ]
    run_command(cmd, log_path)


def parse_traceback_tsv(path: Path) -> List[HSP]:
    hsps: List[HSP] = []
    with path.open('r', encoding='utf-8', errors='replace') as handle:
        for lineno, raw in enumerate(handle, start=1):
            if not raw.strip() or raw.startswith('#'):
                continue
            cols = raw.rstrip('\n').split('\t')
            if len(cols) < len(TRACEBACK_FIELDS):
                raise ValueError(
                    f'{path} line {lineno}: expected an enriched tBLASTn TSV with {len(TRACEBACK_FIELDS)} columns '
                    f'({", ".join(TRACEBACK_FIELDS)}); found {len(cols)}.'
                )
            d = dict(zip(TRACEBACK_FIELDS, cols[:len(TRACEBACK_FIELDS)]))
            qseq = d['qseq'].upper()
            sseq = d['sseq'].upper()
            if len(qseq) != len(sseq):
                raise ValueError(f'{path} line {lineno}: qseq and sseq have different lengths.')
            hsps.append(HSP(
                qseqid=d['qseqid'], sseqid=d['sseqid'], qlen=int(d['qlen']), slen=int(d['slen']),
                pident=float(d['pident']), length=int(d['length']), mismatch=int(d['mismatch']),
                gapopen=int(d['gapopen']), gaps=int(d['gaps']), qstart=int(d['qstart']), qend=int(d['qend']),
                sstart=int(d['sstart']), send=int(d['send']), sframe=int(d['sframe']),
                evalue=float(d['evalue']), bitscore=float(d['bitscore']), qseq=qseq, sseq=sseq,
                btop=d['btop'], line_no=lineno,
            ))
    return hsps


def hsp_to_row(h: HSP, reason: str = '') -> List[str]:
    return [
        h.qseqid, h.sseqid, str(h.qlen), str(h.slen), f'{h.pident:.6g}', str(h.length),
        str(h.mismatch), str(h.gapopen), str(h.gaps), str(h.qstart), str(h.qend),
        str(h.sstart), str(h.send), str(h.sframe), f'{h.evalue:.6g}', f'{h.bitscore:.6g}',
        h.qseq, h.sseq, h.btop, reason,
    ]


def write_hsp_table(path: Path, hsps_with_reason: Iterable[Tuple[HSP, str]]) -> None:
    with path.open('w', encoding='utf-8', newline='') as out:
        writer = csv.writer(out, delimiter='\t')
        writer.writerow(TRACEBACK_FIELDS + ['reason'])
        for h, reason in hsps_with_reason:
            writer.writerow(hsp_to_row(h, reason))


def select_single_best_hsp_per_read(
    hsps: List[HSP], outdir: Path, score_eps: float = 1e-9
) -> Tuple[List[HSP], List[HSP], List[HSP]]:
    groups: DefaultDict[str, List[HSP]] = defaultdict(list)
    for h in hsps:
        groups[h.sseqid].append(h)

    selected: List[HSP] = []
    discarded: List[Tuple[HSP, str]] = []
    ambiguous: List[Tuple[HSP, str]] = []

    for read_id, group in sorted(groups.items()):
        ranked = sorted(group, key=lambda h: (-h.bitscore, h.evalue, -h.length, h.qstart, h.sstart))
        max_score = ranked[0].bitscore
        top = [h for h in ranked if abs(h.bitscore - max_score) <= score_eps]
        top_signatures = {h.placement_signature for h in top}
        if len(top_signatures) > 1:
            for h in top:
                ambiguous.append((h, 'tied_top_bitscore_distinct_placement_excluded'))
            for h in ranked[len(top):]:
                discarded.append((h, 'lower_bitscore_than_ambiguous_top_HSPs'))
            continue
        chosen = top[0]
        selected.append(chosen)
        for h in ranked:
            if h is chosen:
                continue
            reason = 'duplicate_top_placement_ignored' if abs(h.bitscore - max_score) <= score_eps else 'lower_bitscore_than_selected_HSP'
            discarded.append((h, reason))

    write_hsp_table(outdir / 'selected_best_hsps.tsv', [(h, 'selected_highest_bitscore') for h in selected])
    write_hsp_table(outdir / 'discarded_secondary_hsps.tsv', discarded)
    write_hsp_table(outdir / 'ambiguous_hsps.tsv', ambiguous)
    return selected, [h for h, _ in discarded], [h for h, _ in ambiguous]


# ---------------------------------------------------------------------------
# Read projection via tBLASTn traceback
# ---------------------------------------------------------------------------

@dataclass
class InsertionObservation:
    read_id: str
    anchor_qaa: int           # after this anchor AA; 0 = before the first
    anchor_nt: int            # NT position after which the insertion occurs
    seq_nt: str
    seq_aa: str


@dataclass
class DeletionObservation:
    read_id: str
    start_qaa: int
    end_qaa: int
    start_nt: int
    end_nt: int


@dataclass
class ReadProjection:
    read_id: str
    hsp: HSP
    base_calls: Dict[int, str] = field(default_factory=dict)  # ref NT 1-based -> read base
    qaa_covered_with_codon: Set[int] = field(default_factory=set)
    insertions: List[InsertionObservation] = field(default_factory=list)
    deletions: List[DeletionObservation] = field(default_factory=list)
    codon_translation_mismatches: int = 0
    extraction_warnings: List[str] = field(default_factory=list)


def subject_oriented_cursor(read_nt: str, hsp: HSP) -> Tuple[str, int, str]:
    """Returns the oriented sequence, the 0-based cursor of the first aligned codon, and the orientation."""
    seq = sanitize_nt(read_nt, keep_gaps=False)
    reverse = (hsp.sframe < 0) or (hsp.sstart > hsp.send)
    if reverse:
        oriented = revcomp(seq)
        cursor = len(seq) - hsp.sstart
        orient = '-'
    else:
        oriented = seq
        cursor = hsp.sstart - 1
        orient = '+'
    return oriented, cursor, orient


def project_one_hsp(hsp: HSP, read_nt: str, anchor: AnchorInfo) -> ReadProjection:
    proj = ReadProjection(read_id=hsp.sseqid, hsp=hsp)
    oriented, cursor, orient = subject_oriented_cursor(read_nt, hsp)
    if cursor < 0 or cursor >= len(oriented):
        proj.extraction_warnings.append(f'invalid_subject_cursor={cursor};orientation={orient}')

    qpos = hsp.qstart - 1
    insertion_codons: List[str] = []
    insertion_aas: List[str] = []
    insertion_anchor_qaa: Optional[int] = None
    deletion_start: Optional[int] = None
    deletion_end: Optional[int] = None

    def flush_insertion() -> None:
        nonlocal insertion_codons, insertion_aas, insertion_anchor_qaa
        if insertion_codons and insertion_anchor_qaa is not None:
            anchor_nt = insertion_anchor_qaa * 3
            proj.insertions.append(InsertionObservation(
                read_id=hsp.sseqid,
                anchor_qaa=insertion_anchor_qaa,
                anchor_nt=anchor_nt,
                seq_nt=''.join(insertion_codons),
                seq_aa=''.join(insertion_aas),
            ))
        insertion_codons = []
        insertion_aas = []
        insertion_anchor_qaa = None

    def flush_deletion() -> None:
        nonlocal deletion_start, deletion_end
        if deletion_start is not None and deletion_end is not None:
            proj.deletions.append(DeletionObservation(
                read_id=hsp.sseqid,
                start_qaa=deletion_start,
                end_qaa=deletion_end,
                start_nt=(deletion_start - 1) * 3 + 1,
                end_nt=deletion_end * 3,
            ))
        deletion_start = None
        deletion_end = None

    for qchar, schar in zip(hsp.qseq, hsp.sseq):
        codon: Optional[str] = None
        if schar != '-':
            codon = oriented[cursor:cursor + 3]
            cursor += 3
            if len(codon) != 3:
                proj.extraction_warnings.append('aligned_subject_codon_out_of_range')
                codon = 'NNN'
            translated = translate_codon(codon)
            if schar not in {'X', '*'} and translated not in {'X', schar}:
                proj.codon_translation_mismatches += 1

        if qchar == '-':
            flush_deletion()
            if codon is not None:
                if insertion_anchor_qaa is None:
                    insertion_anchor_qaa = qpos
                insertion_codons.append(codon)
                insertion_aas.append(schar)
            continue

        # query advanced to a real position of the anchor protein
        flush_insertion()
        qpos += 1
        if qpos < 1 or qpos > len(anchor.anchor_aa):
            proj.extraction_warnings.append(f'query_position_out_of_anchor={qpos}')
            continue

        if schar == '-':
            if deletion_start is None:
                deletion_start = qpos
            deletion_end = qpos
            continue

        flush_deletion()
        assert codon is not None
        ref_start = (qpos - 1) * 3 + 1
        for offset, base in enumerate(codon):
            if base in DNA_BASES:
                proj.base_calls[ref_start + offset] = base
        proj.qaa_covered_with_codon.add(qpos)

    flush_insertion()
    flush_deletion()
    return proj


def write_placement_audit(path: Path, projections: Sequence[ReadProjection]) -> None:
    with path.open('w', encoding='utf-8', newline='') as out:
        writer = csv.writer(out, delimiter='\t')
        writer.writerow([
            'read_id', 'bitscore', 'qstart', 'qend', 'sstart', 'send', 'sframe',
            'ref_nt_bases_deposited', 'n_insertions', 'insertions', 'n_deletions',
            'deletions', 'codon_translation_mismatches', 'warnings'
        ])
        for p in sorted(projections, key=lambda x: (x.hsp.qstart, x.read_id)):
            insertions = ';'.join(f'after_nt{ins.anchor_nt}:{ins.seq_nt}:{ins.seq_aa}' for ins in p.insertions) or '.'
            deletions = ';'.join(f'{d.start_nt}-{d.end_nt}' for d in p.deletions) or '.'
            writer.writerow([
                p.read_id, f'{p.hsp.bitscore:.6g}', p.hsp.qstart, p.hsp.qend, p.hsp.sstart, p.hsp.send,
                p.hsp.sframe, len(p.base_calls), len(p.insertions), insertions, len(p.deletions), deletions,
                p.codon_translation_mismatches, ';'.join(p.extraction_warnings) or '.',
            ])


# ---------------------------------------------------------------------------
# Indel events
# ---------------------------------------------------------------------------

@dataclass
class AcceptedInsertion:
    anchor_nt: int
    length: int
    seq_nt: str
    alt_count: int
    ref_count: int
    total_spanning: int
    alt_frac: float
    allele_sequences: Dict[str, int]
    existing_msa_slots: List[int] = field(default_factory=list)  # original MSA col0
    dynamic_slots: List[AxisKey] = field(default_factory=list)


@dataclass
class AcceptedDeletion:
    start_nt: int
    end_nt: int
    seq_ref: str
    alt_count: int
    ref_count: int
    total_spanning: int
    alt_frac: float

    @property
    def length(self) -> int:
        return self.end_nt - self.start_nt + 1


def insertion_ref_support(anchor_nt: int, projections: Sequence[ReadProjection]) -> int:
    if anchor_nt <= 0:
        return 0
    left_qaa = anchor_nt // 3
    right_qaa = left_qaa + 1
    support = 0
    for p in projections:
        has_event = any(ins.anchor_nt == anchor_nt for ins in p.insertions)
        if has_event:
            continue
        if left_qaa in p.qaa_covered_with_codon and right_qaa in p.qaa_covered_with_codon:
            support += 1
    return support


def infer_accepted_insertions(
    projections: Sequence[ReadProjection],
    min_alt_count: int,
    support_frac: float,
) -> Tuple[List[AcceptedInsertion], List[dict]]:
    by_anchor_len: DefaultDict[int, DefaultDict[int, List[str]]] = defaultdict(lambda: defaultdict(list))
    for p in projections:
        for ins in p.insertions:
            if ins.anchor_nt <= 0 or len(ins.seq_nt) == 0:
                continue
            by_anchor_len[ins.anchor_nt][len(ins.seq_nt)].append(ins.seq_nt)

    accepted: List[AcceptedInsertion] = []
    audit: List[dict] = []
    for anchor_nt, by_len in sorted(by_anchor_len.items()):
        length_counts = {length: len(seqs) for length, seqs in by_len.items()}
        best_count = max(length_counts.values())
        best_lengths = [length for length, n in length_counts.items() if n == best_count]
        ref_count = insertion_ref_support(anchor_nt, projections)
        if len(best_lengths) != 1:
            audit.append({
                'type': 'INS', 'pos': anchor_nt, 'length': ','.join(map(str, sorted(best_lengths))),
                'dp': ref_count + best_count, 'ad_ref': ref_count, 'ad_alt': best_count,
                'alt_frac': 'NA', 'status': 'reject_ambiguous_length_tie', 'seq': '.',
                'reason': f'tied_insertion_lengths={best_lengths}',
            })
            continue
        length = best_lengths[0]
        seqs = by_len[length]
        total = ref_count + len(seqs)
        frac = (len(seqs) / total) if total else 1.0
        per_pos: List[Counter] = [Counter() for _ in range(length)]
        for seq in seqs:
            for i, base in enumerate(seq):
                if base in DNA_BASES:
                    per_pos[i][base] += 1
        consensus = ''.join(majority_base(c) for c in per_pos)
        seq_counts = dict(Counter(seqs))
        status = 'accept' if len(seqs) >= min_alt_count and frac >= support_frac else 'reject_support'
        audit.append({
            'type': 'INS', 'pos': anchor_nt, 'length': length, 'dp': total,
            'ad_ref': ref_count, 'ad_alt': len(seqs), 'alt_frac': frac, 'status': status,
            'seq': consensus, 'reason': f'length_counts={length_counts};alleles={seq_counts}',
        })
        if status == 'accept':
            accepted.append(AcceptedInsertion(
                anchor_nt=anchor_nt, length=length, seq_nt=consensus, alt_count=len(seqs),
                ref_count=ref_count, total_spanning=total, alt_frac=frac, allele_sequences=seq_counts,
            ))
    return accepted, audit


def deletion_ref_support(start_nt: int, end_nt: int, projections: Sequence[ReadProjection]) -> int:
    start_qaa = (start_nt - 1) // 3 + 1
    end_qaa = end_nt // 3
    support = 0
    needed = set(range(start_qaa, end_qaa + 1))
    for p in projections:
        if needed.issubset(p.qaa_covered_with_codon):
            support += 1
    return support


def infer_accepted_deletions(
    projections: Sequence[ReadProjection], anchor_nt_seq: str, min_alt_count: int, support_frac: float
) -> Tuple[List[AcceptedDeletion], List[dict]]:
    observations: Counter = Counter()
    for p in projections:
        for deletion in p.deletions:
            observations[(deletion.start_nt, deletion.end_nt)] += 1
    candidates: List[AcceptedDeletion] = []
    audit: List[dict] = []
    for (start, end), alt_count in sorted(observations.items()):
        ref_count = deletion_ref_support(start, end, projections)
        total = alt_count + ref_count
        frac = (alt_count / total) if total else 1.0
        status = 'accept' if alt_count >= min_alt_count and frac >= support_frac else 'reject_support'
        seq_ref = anchor_nt_seq[start - 1:end]
        audit.append({
            'type': 'DEL', 'pos': start - 1 if start > 1 else 1, 'start_nt': start, 'end_nt': end,
            'length': end - start + 1, 'dp': total, 'ad_ref': ref_count, 'ad_alt': alt_count,
            'alt_frac': frac, 'status': status, 'seq': seq_ref,
            'reason': f'deletion_interval={start}-{end}',
        })
        if status == 'accept':
            candidates.append(AcceptedDeletion(start, end, seq_ref, alt_count, ref_count, total, frac))
    # For overlapping events, keep only the most supported one; never apply two overlapping ones.
    accepted: List[AcceptedDeletion] = []
    for cand in sorted(candidates, key=lambda d: (-d.alt_count, -d.alt_frac, -d.length, d.start_nt)):
        if any(not (cand.end_nt < x.start_nt or cand.start_nt > x.end_nt) for x in accepted):
            for row in audit:
                if row.get('type') == 'DEL' and row.get('start_nt') == cand.start_nt and row.get('end_nt') == cand.end_nt:
                    row['status'] = 'reject_overlapping_stronger_deletion'
            continue
        accepted.append(cand)
    accepted.sort(key=lambda d: d.start_nt)
    return accepted, audit


# ---------------------------------------------------------------------------
# Expanded MSA axis and base stacks
# ---------------------------------------------------------------------------

@dataclass
class ExpandedAxis:
    keys: List[AxisKey]
    key_to_index: Dict[AxisKey, int]
    insertion_slots: Dict[int, List[AxisKey]]  # anchor_nt -> slots in order


def assign_insertion_slots(anchor: AnchorInfo, insertions: List[AcceptedInsertion]) -> ExpandedAxis:
    insertion_slots: Dict[int, List[AxisKey]] = {}
    dynamic_after_col: DefaultDict[int, List[AxisKey]] = defaultdict(list)

    for ins in insertions:
        if ins.anchor_nt not in anchor.refpos_to_msa_col:
            raise ValueError(f'Insertion after NT {ins.anchor_nt} is outside the anchor CDS.')
        left_col = anchor.refpos_to_msa_col[ins.anchor_nt]
        next_ref_pos = ins.anchor_nt + 1
        next_col = anchor.refpos_to_msa_col.get(next_ref_pos, anchor.msa_len)
        existing = [
            col for col in range(left_col + 1, next_col)
            if anchor.anchor_aligned_nt[col] == '-'
        ]
        slots: List[AxisKey] = [('msa', col, 0) for col in existing[:ins.length]]
        remaining = ins.length - len(slots)
        if remaining > 0:
            inject_after = existing[-1] if existing else left_col
            dyn = [('dyn', ins.anchor_nt, i) for i in range(remaining)]
            dynamic_after_col[inject_after].extend(dyn)
            slots.extend(dyn)
            ins.dynamic_slots = dyn
        ins.existing_msa_slots = existing[:ins.length]
        insertion_slots[ins.anchor_nt] = slots

    keys: List[AxisKey] = []
    for col in range(anchor.msa_len):
        keys.append(('msa', col, 0))
        keys.extend(dynamic_after_col.get(col, []))
    return ExpandedAxis(keys=keys, key_to_index={key: i for i, key in enumerate(keys)}, insertion_slots=insertion_slots)


def build_base_stacks(projections: Sequence[ReadProjection]) -> Dict[int, Counter]:
    stacks: DefaultDict[int, Counter] = defaultdict(Counter)
    for p in projections:
        for pos, base in p.base_calls.items():
            if base in DNA_BASES:
                stacks[pos][base] += 1
    return dict(stacks)


def build_insertion_stacks(
    projections: Sequence[ReadProjection], accepted: Sequence[AcceptedInsertion]
) -> Dict[int, List[Counter]]:
    out: Dict[int, List[Counter]] = {ins.anchor_nt: [Counter() for _ in range(ins.length)] for ins in accepted}
    lengths = {ins.anchor_nt: ins.length for ins in accepted}
    for p in projections:
        for obs in p.insertions:
            if obs.anchor_nt not in lengths or len(obs.seq_nt) != lengths[obs.anchor_nt]:
                continue
            for i, base in enumerate(obs.seq_nt):
                if base in DNA_BASES:
                    out[obs.anchor_nt][i][base] += 1
    return out


def deletion_mask_positions(deletions: Sequence[AcceptedDeletion], dp: int) -> Set[int]:
    masked: Set[int] = set()
    for deletion in deletions:
        if deletion.alt_count >= dp:
            masked.update(range(deletion.start_nt, deletion.end_nt + 1))
    return masked


def insertion_supported_at_dp(ins: AcceptedInsertion, dp: int) -> bool:
    return ins.alt_count >= dp


# ---------------------------------------------------------------------------
# FASTAs: legacy-compatible and indel-aware consensuses
# ---------------------------------------------------------------------------

@dataclass
class ConsensusSet:
    major_legacy: str
    iupac_legacy: str
    major_indelaware: str
    iupac_indelaware: str


def build_consensus_set(
    anchor: AnchorInfo,
    base_stacks: Dict[int, Counter],
    insertion_stacks: Dict[int, List[Counter]],
    insertions: Sequence[AcceptedInsertion],
    deletions: Sequence[AcceptedDeletion],
    dp: int,
) -> ConsensusSet:
    ins_by_anchor = {x.anchor_nt: x for x in insertions}
    deleted = deletion_mask_positions(deletions, dp)
    major_legacy: List[str] = []
    iupac_legacy: List[str] = []
    major_indel: List[str] = []
    iupac_indel: List[str] = []

    for pos, ref_base in enumerate(anchor.anchor_nt, start=1):
        counts = base_stacks.get(pos, Counter())
        depth = sum(counts.values())
        if pos in deleted:
            legacy_major = 'N'
            legacy_iupac = 'N'
            # in indel-aware, the position is removed when the deletion reaches DP
            include_in_indel = False
        else:
            legacy_major = majority_base(counts, ref_base) if depth >= dp else 'N'
            legacy_iupac = iupac_base(counts, ref_base) if depth >= dp else 'N'
            include_in_indel = True
        major_legacy.append(legacy_major)
        iupac_legacy.append(legacy_iupac)
        if include_in_indel:
            major_indel.append(legacy_major)
            iupac_indel.append(legacy_iupac)

        ins = ins_by_anchor.get(pos)
        if ins is None:
            continue
        stacks = insertion_stacks.get(pos, [])
        # Stable coordinates: in the legacy outputs the slots exist at ALL DPs.
        for i in range(ins.length):
            c = stacks[i] if i < len(stacks) else Counter()
            idepth = sum(c.values())
            major_base = majority_base(c) if insertion_supported_at_dp(ins, dp) and idepth >= dp else 'N'
            iupac_val = iupac_base(c) if insertion_supported_at_dp(ins, dp) and idepth >= dp else 'N'
            major_legacy.append(major_base)
            iupac_legacy.append(iupac_val)
            # In indel-aware, the insertion only exists when supported at the requested DP.
            if insertion_supported_at_dp(ins, dp):
                major_indel.append(major_base)
                iupac_indel.append(iupac_val)

    return ConsensusSet(
        major_legacy=''.join(major_legacy),
        iupac_legacy=''.join(iupac_legacy),
        major_indelaware=''.join(major_indel),
        iupac_indelaware=''.join(iupac_indel),
    )


def build_projected_consensus_on_axis(
    anchor: AnchorInfo,
    axis: ExpandedAxis,
    base_stacks: Dict[int, Counter],
    insertion_stacks: Dict[int, List[Counter]],
    insertions: Sequence[AcceptedInsertion],
    deletions: Sequence[AcceptedDeletion],
    dp: int,
) -> str:
    result = ['-'] * len(axis.keys)
    deleted = deletion_mask_positions(deletions, dp)
    for pos, ref_base in enumerate(anchor.anchor_nt, start=1):
        col = anchor.refpos_to_msa_col[pos]
        key = ('msa', col, 0)
        idx = axis.key_to_index[key]
        counts = base_stacks.get(pos, Counter())
        depth = sum(counts.values())
        result[idx] = 'N' if pos in deleted else (majority_base(counts, ref_base) if depth >= dp else 'N')
    for ins in insertions:
        slots = axis.insertion_slots[ins.anchor_nt]
        stacks = insertion_stacks.get(ins.anchor_nt, [])
        for i, key in enumerate(slots):
            counts = stacks[i] if i < len(stacks) else Counter()
            depth = sum(counts.values())
            result[axis.key_to_index[key]] = (
                majority_base(counts) if insertion_supported_at_dp(ins, dp) and depth >= dp else 'N'
            )
    return ''.join(result)


def write_projected_reads_and_msa(
    outdir: Path,
    anchor: AnchorInfo,
    axis: ExpandedAxis,
    projections: Sequence[ReadProjection],
    insertions: Sequence[AcceptedInsertion],
) -> None:
    accepted_len = {x.anchor_nt: x.length for x in insertions}
    records_nt: List[Tuple[str, str]] = []
    # Includes the MSA references; new dynamic columns receive a gap.
    for sid, seq in anchor.msa_seqs.items():
        chars: List[str] = []
        for key in axis.keys:
            if key[0] == 'msa':
                chars.append(seq[key[1]])
            else:
                chars.append('-')
        records_nt.append((f'MSA_REF|{sid}', ''.join(chars)))

    for p in sorted(projections, key=lambda x: (x.hsp.qstart, x.read_id)):
        chars = ['-'] * len(axis.keys)
        for refpos, base in p.base_calls.items():
            if refpos in anchor.refpos_to_msa_col:
                key = ('msa', anchor.refpos_to_msa_col[refpos], 0)
                chars[axis.key_to_index[key]] = base
        for obs in p.insertions:
            if obs.anchor_nt not in accepted_len or len(obs.seq_nt) != accepted_len[obs.anchor_nt]:
                continue
            for i, key in enumerate(axis.insertion_slots[obs.anchor_nt]):
                chars[axis.key_to_index[key]] = obs.seq_nt[i]
        records_nt.append((f'READ|{p.read_id}|bitscore={p.hsp.bitscore:.3f}|q={p.hsp.qstart}-{p.hsp.qend}', ''.join(chars)))

    nt_path = outdir / 'reads_nt_projected_on_msa.fasta'
    aa_path = outdir / 'reads_aa_projected_on_msa.fasta'
    write_fasta(nt_path, records_nt)
    aa_records = [(name, translate_aligned_nt(seq)) for name, seq in records_nt]
    write_fasta(aa_path, aa_records)
    # familiar aliases from v1
    shutil.copyfile(nt_path, outdir / 'tblastn_guided_reads_nt_aligned.fasta')
    shutil.copyfile(aa_path, outdir / 'tblastn_guided_reads_aa_aligned.fasta')


# ---------------------------------------------------------------------------
# VCF and legacy-compatible outputs
# ---------------------------------------------------------------------------

@dataclass
class VariantRecord:
    chrom: str
    pos: int
    ref: str
    alt: str
    dp: int
    ad_ref: int
    ad_alt: List[int]
    vtype: str
    accepted: bool = True
    alt_support_for_dp: Optional[int] = None
    filter_name: str = 'PASS'
    info_extra: str = ''

    def sample_gt(self) -> str:
        if not self.ad_alt:
            return './.'
        if self.ad_ref == 0 and max(self.ad_alt) > 0:
            return '1/1'
        if len(self.ad_alt) > 1 and sorted(self.ad_alt, reverse=True)[1] > 0:
            return '1/2'
        return '0/1'

    def to_vcf_line(self) -> str:
        ad = ','.join([str(self.ad_ref)] + [str(x) for x in self.ad_alt])
        info = f'DP={self.dp};TYPE={self.vtype}'
        if self.info_extra:
            info += ';' + self.info_extra
        return '\t'.join([
            self.chrom, str(self.pos), '.', self.ref, self.alt, '.', self.filter_name,
            info, 'GT:DP:AD', f'{self.sample_gt()}:{self.dp}:{ad}'
        ]) + '\n'


def build_variant_records(
    anchor: AnchorInfo,
    base_stacks: Dict[int, Counter],
    insertions: Sequence[AcceptedInsertion],
    deletions: Sequence[AcceptedDeletion],
) -> List[VariantRecord]:
    records: List[VariantRecord] = []
    for pos, ref in enumerate(anchor.anchor_nt, start=1):
        counts = base_stacks.get(pos, Counter())
        dp = sum(counts.values())
        if dp == 0:
            continue
        alts = sorted([(base, n) for base, n in counts.items() if base in DNA_BASES and base != ref and n > 0], key=lambda x: (-x[1], x[0]))
        if not alts:
            continue
        records.append(VariantRecord(
            chrom=anchor.anchor_id, pos=pos, ref=ref, alt=','.join(base for base, _ in alts),
            dp=dp, ad_ref=counts.get(ref, 0), ad_alt=[n for _, n in alts], vtype='SNV',
            alt_support_for_dp=dp,
        ))

    for ins in insertions:
        if ins.anchor_nt < 1 or ins.anchor_nt > len(anchor.anchor_nt):
            continue
        ref = anchor.anchor_nt[ins.anchor_nt - 1]
        records.append(VariantRecord(
            chrom=anchor.anchor_id, pos=ins.anchor_nt, ref=ref, alt=ref + ins.seq_nt,
            dp=ins.total_spanning, ad_ref=ins.ref_count, ad_alt=[ins.alt_count], vtype='INS',
            alt_support_for_dp=ins.alt_count,
            info_extra=f'INSLEN={ins.length};ALTFRAC={ins.alt_frac:.6f}',
        ))
    for deletion in deletions:
        if deletion.start_nt <= 1:
            # A standard VCF would require a preceding anchor base; the event remains in the audit.
            continue
        anchor_pos = deletion.start_nt - 1
        preceding = anchor.anchor_nt[anchor_pos - 1]
        records.append(VariantRecord(
            chrom=anchor.anchor_id, pos=anchor_pos, ref=preceding + deletion.seq_ref, alt=preceding,
            dp=deletion.total_spanning, ad_ref=deletion.ref_count, ad_alt=[deletion.alt_count], vtype='DEL',
            alt_support_for_dp=deletion.alt_count,
            info_extra=f'DELLEN={deletion.length};ALTFRAC={deletion.alt_frac:.6f}',
        ))
    return sorted(records, key=lambda r: (r.pos, 0 if r.vtype == 'SNV' else 1, r.alt))


def write_vcf_gz(path: Path, records: Sequence[VariantRecord], min_dp: Optional[int] = None) -> None:
    selected: List[VariantRecord] = []
    for rec in records:
        if not rec.accepted:
            continue
        if min_dp is None:
            selected.append(rec)
        elif rec.vtype == 'SNV' and rec.dp >= min_dp:
            selected.append(rec)
        elif rec.vtype in {'INS', 'DEL'} and (rec.alt_support_for_dp or 0) >= min_dp:
            selected.append(rec)

    tmp_vcf = path.with_suffix('')  # calls.*.vcf.gz -> calls.*.vcf
    with tmp_vcf.open('w', encoding='utf-8') as out:
        out.write('##fileformat=VCFv4.2\n')
        out.write('##source=briareus_assemble_tblastn_guided_v2A\n')
        out.write('##INFO=<ID=DP,Number=1,Type=Integer,Description="Protein-guided stack depth">\n')
        out.write('##INFO=<ID=TYPE,Number=1,Type=String,Description="Variant type">\n')
        out.write('##INFO=<ID=INSLEN,Number=1,Type=Integer,Description="Insertion length in nt">\n')
        out.write('##INFO=<ID=DELLEN,Number=1,Type=Integer,Description="Deletion length in nt">\n')
        out.write('##INFO=<ID=ALTFRAC,Number=1,Type=Float,Description="Fraction of reads supporting indel">\n')
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Heuristic genotype for downstream compatibility">\n')
        out.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Protein-guided depth">\n')
        out.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths in protein-guided stack">\n')
        out.write(f'##contig=<ID={records[0].chrom if records else "."}>\n')
        out.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n')
        for rec in selected:
            out.write(rec.to_vcf_line())

    # When available, bgzip+tabix keep the same convention as the old assembler.
    # Without bgzip, the post-assembly scripts can still read the .gz via gzip.
    if shutil.which('bgzip'):
        with path.open('wb') as compressed:
            proc = subprocess.run(['bgzip', '-f', '-c', str(tmp_vcf)], stdout=compressed, stderr=subprocess.PIPE)
        if proc.returncode != 0:
            raise RuntimeError(f'bgzip failed to compress {tmp_vcf}: {proc.stderr.decode(errors="replace")}')
        tmp_vcf.unlink(missing_ok=True)
        if shutil.which('tabix'):
            subprocess.run(['tabix', '-f', '-p', 'vcf', str(path)], check=True)
    else:
        with tmp_vcf.open('rb') as inp, gzip.open(path, 'wb') as out:
            shutil.copyfileobj(inp, out)
        tmp_vcf.unlink(missing_ok=True)


def write_depth_outputs(
    outdir: Path, anchor: AnchorInfo, base_stacks: Dict[int, Counter], axis: ExpandedAxis,
    insertion_stacks: Dict[int, List[Counter]], insertions: Sequence[AcceptedInsertion], dps: Sequence[int]
) -> None:
    with (outdir / 'depth.tsv').open('w', encoding='utf-8') as out:
        for pos in range(1, len(anchor.anchor_nt) + 1):
            out.write(f'{anchor.anchor_id}\t{pos}\t{sum(base_stacks.get(pos, Counter()).values())}\n')
    for dp in dps:
        low = [pos for pos in range(1, len(anchor.anchor_nt) + 1) if sum(base_stacks.get(pos, Counter()).values()) < dp]
        with (outdir / f'lowcov_dp{dp}.bed').open('w', encoding='utf-8') as out:
            if low:
                start = prev = low[0]
                for pos in low[1:]:
                    if pos == prev + 1:
                        prev = pos
                    else:
                        out.write(f'{anchor.anchor_id}\t{start - 1}\t{prev}\n')
                        start = prev = pos
                out.write(f'{anchor.anchor_id}\t{start - 1}\t{prev}\n')

    with (outdir / 'depth_by_nt_projected.tsv').open('w', encoding='utf-8', newline='') as out:
        writer = csv.writer(out, delimiter='\t')
        writer.writerow(['axis_index_1based', 'axis_type', 'msa_col_1based', 'anchor_ref_pos', 'insertion_anchor_ref_pos', 'insertion_offset', 'depth', 'counts'])
        reverse_ref = {col: pos for pos, col in anchor.refpos_to_msa_col.items()}
        insert_slot_counter: Dict[AxisKey, Tuple[int, int]] = {}
        for ins in insertions:
            for offset, key in enumerate(axis.insertion_slots[ins.anchor_nt], start=1):
                insert_slot_counter[key] = (ins.anchor_nt, offset)
        for index, key in enumerate(axis.keys, start=1):
            if key in insert_slot_counter:
                a, off = insert_slot_counter[key]
                counts = insertion_stacks[a][off - 1]
                writer.writerow([index, 'insertion', key[1] + 1 if key[0] == 'msa' else '.', '.', a, off, sum(counts.values()), dict(counts)])
            elif key[0] == 'msa' and key[1] in reverse_ref:
                pos = reverse_ref[key[1]]
                counts = base_stacks.get(pos, Counter())
                writer.writerow([index, 'anchor', key[1] + 1, pos, '.', '.', sum(counts.values()), dict(counts)])
            else:
                writer.writerow([index, 'msa_gap', key[1] + 1 if key[0] == 'msa' else '.', '.', '.', '.', 0, '{}'])

    if len(axis.keys) % 3 == 0:
        with (outdir / 'depth_by_codon.tsv').open('w', encoding='utf-8', newline='') as out:
            writer = csv.writer(out, delimiter='\t')
            writer.writerow(['codon_axis_index_1based', 'nt_axis_start', 'nt_axis_end', 'min_dp', 'mean_dp'])
            # rederive depths quickly using table semantics
            depths: List[int] = []
            reverse_ref = {col: pos for pos, col in anchor.refpos_to_msa_col.items()}
            slot_lookup: Dict[AxisKey, Counter] = {}
            for ins in insertions:
                for i, key in enumerate(axis.insertion_slots[ins.anchor_nt]):
                    slot_lookup[key] = insertion_stacks[ins.anchor_nt][i]
            for key in axis.keys:
                if key in slot_lookup:
                    depths.append(sum(slot_lookup[key].values()))
                elif key[0] == 'msa' and key[1] in reverse_ref:
                    depths.append(sum(base_stacks.get(reverse_ref[key[1]], Counter()).values()))
                else:
                    depths.append(0)
            for i in range(0, len(depths), 3):
                chunk = depths[i:i+3]
                writer.writerow([i // 3 + 1, i + 1, i + 3, min(chunk), f'{sum(chunk)/3:.4f}'])


def write_indel_outputs(
    outdir: Path, anchor: AnchorInfo, insertion_audit: Sequence[dict], deletion_audit: Sequence[dict],
    insertions: Sequence[AcceptedInsertion], deletions: Sequence[AcceptedDeletion], axis: ExpandedAxis,
) -> None:
    with (outdir / 'indel_variant_audit.tsv').open('w', encoding='utf-8', newline='') as out:
        writer = csv.writer(out, delimiter='\t')
        writer.writerow(['chrom', 'pos', 'type', 'len', 'dp', 'ad_ref', 'ad_alt', 'alt_frac', 'gt', 'frame_ok', 'msa_match', 'reason', 'status'])
        for row in list(insertion_audit) + list(deletion_audit):
            alt_frac = row['alt_frac'] if isinstance(row['alt_frac'], str) else f"{row['alt_frac']:.6f}"
            dp = row['dp']
            ad_ref = row['ad_ref']
            ad_alt = row['ad_alt']
            gt = '1/1' if ad_ref == 0 and ad_alt > 0 else '0/1'
            length = row['length']
            frame_ok = (int(length) % 3 == 0) if isinstance(length, int) else 'NA'
            msa_match = 'traceback_projected'
            writer.writerow([
                anchor.anchor_id, row['pos'], row['type'], length, dp, ad_ref, ad_alt, alt_frac, gt,
                frame_ok, msa_match, row['reason'], row['status'],
            ])

    # Compatibility with post-assembly scripts: they look up insertion_block, ref_anchor_left, and candidate_seqs.
    with (outdir / 'indel_blocks_from_msa.tsv').open('w', encoding='utf-8', newline='') as out:
        writer = csv.writer(out, delimiter='\t')
        writer.writerow(['msa_ref_id', 'msa_col_start', 'msa_col_end', 'block_len', 'block_type', 'ref_anchor_left', 'ref_start', 'ref_end', 'allowed_3n', 'tolerance', 'gap_counts', 'nongap_counts', 'candidate_seqs', 'ref_block_seq'])
        for ins in insertions:
            slots = axis.insertion_slots.get(ins.anchor_nt, [])
            msa_cols = [key[1] + 1 for key in slots if key[0] == 'msa']
            col_start = min(msa_cols) if msa_cols else 'dynamic'
            col_end = max(msa_cols) if msa_cols else 'dynamic'
            writer.writerow([
                anchor.anchor_id, col_start, col_end, ins.length, 'insertion_block', ins.anchor_nt,
                ins.anchor_nt, ins.anchor_nt, ins.length % 3 == 0, 0, '.', '.', ins.seq_nt, '',
            ])
        for deletion in deletions:
            start_col = anchor.refpos_to_msa_col[deletion.start_nt] + 1
            end_col = anchor.refpos_to_msa_col[deletion.end_nt] + 1
            writer.writerow([
                anchor.anchor_id, start_col, end_col, deletion.length, 'deletion_block', deletion.start_nt - 1,
                deletion.start_nt, deletion.end_nt, deletion.length % 3 == 0, 0, '.', '.', '', deletion.seq_ref,
            ])


# ---------------------------------------------------------------------------
# Main program
# ---------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description='BRIAREUS v2A: NT/AA assembly strictly guided by tBLASTn traceback.'
    )
    parser.add_argument('--msa', default='CDS_aligned.fasta', help='Codon-aware NT MSA with multiple homologous CDSs.')
    parser.add_argument('--anchor-id', required=True, help='Exact ID of a sequence within the MSA used as the anchor/tBLASTn query.')
    parser.add_argument('--hits', required=True, help='NT FASTA with reads/hits already recruited for the gene.')
    parser.add_argument('--outdir', default='.', help='Output directory.')
    parser.add_argument('--threads', type=int, default=4, help='Threads for tBLASTn.')
    parser.add_argument('--dp-thresholds', default='1,3,7', help='DP threshold(s) for the consensus, comma-separated.')
    parser.add_argument('--evalue', type=float, default=1e-5, help='E-value for the internal tBLASTn.')
    parser.add_argument('--max-hsps', type=int, default=20, help='Maximum number of HSPs reported per read for audit/selection.')
    parser.add_argument('--seg', choices=['yes', 'no'], default='no', help='SEG filter in tBLASTn; "no" favors coiled-coil/low-complexity regions in the already-recruited reads.')
    parser.add_argument('--traceback-tsv', default=None, help='Already-generated enriched TSV; when provided, skips running the internal tBLASTn.')
    parser.add_argument('--indel-support-frac', type=float, default=0.60, help='Minimum fraction of reads spanning the event to accept an INS/DEL.')
    parser.add_argument('--indel-min-alt-count', type=int, default=1, help='Minimum number of reads supporting an INS/DEL to accept the event.')
    parser.add_argument('--write-aligned-msa-consensus', action='store_true', default=True, help='Generates consensuses projected onto the full MSA axis.')
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    log_path = outdir / 'run.log'
    log_path.write_text('', encoding='utf-8')

    msa_path = Path(args.msa).resolve()
    hits_path = Path(args.hits).resolve()
    if not msa_path.exists():
        raise FileNotFoundError(f'Could not find MSA: {msa_path}')
    if not hits_path.exists():
        raise FileNotFoundError(f'Could not find hits FASTA: {hits_path}')
    dps = parse_dp_list(args.dp_thresholds)

    anchor = load_anchor_from_msa(msa_path, args.anchor_id)
    reads = read_fasta(hits_path, keep_gaps=False)
    anchor_cds_path = outdir / 'anchor_cds_from_msa.fasta'
    anchor_aa_path = outdir / 'anchor_aa_from_msa.fasta'
    ref_cds_path = outdir / 'ref_cds.fasta'
    write_fasta(anchor_cds_path, [(anchor.anchor_id, anchor.anchor_nt)])
    write_fasta(anchor_aa_path, [(anchor.anchor_id, anchor.anchor_aa)])
    write_fasta(ref_cds_path, [(anchor.anchor_id, anchor.anchor_nt)])

    traceback_path = outdir / 'hits_tblastn_traceback.tsv'
    if args.traceback_tsv:
        supplied = Path(args.traceback_tsv).resolve()
        if not supplied.exists():
            raise FileNotFoundError(f'Could not find --traceback-tsv: {supplied}')
        shutil.copyfile(supplied, traceback_path)
        with log_path.open('a', encoding='utf-8') as log:
            log.write(f'[INFO] Using the provided traceback TSV: {supplied}\n')
    else:
        run_tblastn(
            anchor_aa_path=anchor_aa_path, hits_path=hits_path, output_tsv=traceback_path,
            threads=args.threads, evalue=args.evalue, max_hsps=args.max_hsps, seg=args.seg,
            log_path=log_path,
        )

    hsps = parse_traceback_tsv(traceback_path)
    selected_hsps, discarded_hsps, ambiguous_hsps = select_single_best_hsp_per_read(hsps, outdir)
    projections: List[ReadProjection] = []
    missing_subjects: List[str] = []
    for hsp in selected_hsps:
        if hsp.sseqid not in reads:
            missing_subjects.append(hsp.sseqid)
            continue
        projections.append(project_one_hsp(hsp, reads[hsp.sseqid], anchor))
    if missing_subjects:
        raise ValueError(f'HSPs refer to IDs missing from {hits_path}: {", ".join(missing_subjects[:10])}')
    write_placement_audit(outdir / 'placement_audit.tsv', projections)

    accepted_insertions, insertion_audit = infer_accepted_insertions(
        projections, min_alt_count=args.indel_min_alt_count, support_frac=args.indel_support_frac
    )
    accepted_deletions, deletion_audit = infer_accepted_deletions(
        projections, anchor.anchor_nt, min_alt_count=args.indel_min_alt_count, support_frac=args.indel_support_frac
    )
    axis = assign_insertion_slots(anchor, accepted_insertions)
    base_stacks = build_base_stacks(projections)
    insertion_stacks = build_insertion_stacks(projections, accepted_insertions)

    write_projected_reads_and_msa(outdir, anchor, axis, projections, accepted_insertions)
    write_depth_outputs(outdir, anchor, base_stacks, axis, insertion_stacks, accepted_insertions, dps)
    write_indel_outputs(outdir, anchor, insertion_audit, deletion_audit, accepted_insertions, accepted_deletions, axis)

    variant_records = build_variant_records(anchor, base_stacks, accepted_insertions, accepted_deletions)
    write_vcf_gz(outdir / 'calls.raw.vcf.gz', variant_records, min_dp=None)
    for dp in dps:
        write_vcf_gz(outdir / f'calls.filtered_dp{dp}.vcf.gz', variant_records, min_dp=dp)

    master_records: List[Tuple[str, str]] = [(f'ref_cds|id={anchor.anchor_id}|len={len(anchor.anchor_nt)}', anchor.anchor_nt)]
    report: List[str] = [
        'BRIAREUS_ASSEMBLER: briareus_assemble_tblastn_guided_v2A.py',
        f'MSA_FASTA: {msa_path}',
        f'ANCHOR_ID: {anchor.anchor_id}',
        f'ANCHOR_CDS_LEN: {len(anchor.anchor_nt)}',
        f'ANCHOR_AA_LEN: {len(anchor.anchor_aa)}',
        f'HITS_FASTA: {hits_path}',
        f'NUM_HITS_FASTA_RECORDS: {len(reads)}',
        f'NUM_TBLASTN_HSPS_RAW: {len(hsps)}',
        f'NUM_SELECTED_READ_HSPS: {len(selected_hsps)}',
        f'NUM_DISCARDED_SECONDARY_HSPS: {len(discarded_hsps)}',
        f'NUM_AMBIGUOUS_TOP_HSPS: {len(ambiguous_hsps)}',
        f'DP_THRESHOLDS: {",".join(map(str, dps))}',
        f'INDEL_SUPPORT_FRAC_MIN: {args.indel_support_frac}',
        f'INDEL_MIN_ALT_COUNT: {args.indel_min_alt_count}',
        f'NUM_ACCEPTED_INSERTIONS: {len(accepted_insertions)}',
        f'NUM_ACCEPTED_DELETIONS: {len(accepted_deletions)}',
    ]
    for ins in accepted_insertions:
        report.append(f'ACCEPTED_INS: after_ref_nt={ins.anchor_nt};len={ins.length};seq={ins.seq_nt};alt_reads={ins.alt_count};ref_reads={ins.ref_count};frac={ins.alt_frac:.6f}')
    for deletion in accepted_deletions:
        report.append(f'ACCEPTED_DEL: ref_nt={deletion.start_nt}-{deletion.end_nt};len={deletion.length};alt_reads={deletion.alt_count};ref_reads={deletion.ref_count};frac={deletion.alt_frac:.6f}')

    for dp in dps:
        cons = build_consensus_set(anchor, base_stacks, insertion_stacks, accepted_insertions, accepted_deletions, dp)
        n_legacy = cons.major_legacy.count('N')
        major_name = f'major_dp{dp}|ref={anchor.anchor_id}|len={len(cons.major_legacy)}|Ns={n_legacy}|protein_guided=yes|coordinate_stable=yes'
        iupac_name = f'iupac_dp{dp}|ref={anchor.anchor_id}|len={len(cons.iupac_legacy)}|Ns={cons.iupac_legacy.count("N")}|protein_guided=yes|coordinate_stable=yes'
        write_fasta(outdir / f'consensus_cds_major_dp{dp}.fasta', [(major_name, cons.major_legacy)])
        write_fasta(outdir / f'consensus_cds_iupac_dp{dp}.fasta', [(iupac_name, cons.iupac_legacy)])
        write_fasta(outdir / f'consensus_aa_frame1_dp{dp}.fasta', [(f'major_dp{dp}_frame1|coordinate_stable=yes', translate_ungapped_nt(cons.major_legacy))])
        write_fasta(outdir / f'consensus_cds_major_dp{dp}_indelaware.fasta', [(f'major_dp{dp}|ref={anchor.anchor_id}|indelaware=yes', cons.major_indelaware)])
        write_fasta(outdir / f'consensus_cds_iupac_dp{dp}_indelaware.fasta', [(f'iupac_dp{dp}|ref={anchor.anchor_id}|indelaware=yes', cons.iupac_indelaware)])
        write_fasta(outdir / f'consensus_aa_frame1_dp{dp}_indelaware.fasta', [(f'major_dp{dp}_frame1|indelaware=yes', translate_ungapped_nt(cons.major_indelaware))])
        aligned_cons = build_projected_consensus_on_axis(anchor, axis, base_stacks, insertion_stacks, accepted_insertions, accepted_deletions, dp)
        write_fasta(outdir / f'consensus_cds_major_dp{dp}.aligned.fasta', [(f'major_dp{dp}|msa_axis=yes', aligned_cons)])
        write_fasta(outdir / f'consensus_aa_frame1_dp{dp}.aligned.fasta', [(f'major_dp{dp}|msa_axis=yes', translate_aligned_nt(aligned_cons))])
        master_records.append((major_name, cons.major_legacy))
        master_records.append((iupac_name, cons.iupac_legacy))
        breadth = sum(1 for pos in range(1, len(anchor.anchor_nt) + 1) if sum(base_stacks.get(pos, Counter()).values()) >= dp)
        report.extend([
            f'--- DP_THRESHOLD {dp} ---',
            f'BREADTH_DP>={dp}: {breadth}/{len(anchor.anchor_nt)} ({100.0 * breadth / len(anchor.anchor_nt):.2f}%)',
            f'CONS_MAJOR_DP{dp}_LEN: {len(cons.major_legacy)}',
            f'CONS_MAJOR_DP{dp}_Ns: {n_legacy}',
            f'CONS_MAJOR_DP{dp}_INDELAWARE_LEN: {len(cons.major_indelaware)}',
            f'AA_FRAME1_DP{dp}_INTERNAL_STOP: {"*" in translate_ungapped_nt(cons.major_legacy)[:-1]}',
        ])

    write_fasta(outdir / 'consensus_nt_all_dp.multifasta', master_records)
    with (outdir / 'report.txt').open('w', encoding='utf-8') as out:
        out.write('\n'.join(report) + '\n')

    print('[DONE] tBLASTn-guided v2A assembly finished.')
    print(f'[INFO] Anchor: {anchor.anchor_id}')
    print(f'[INFO] Reads/HSPs used: {len(selected_hsps)} out of {len(reads)} input reads')
    print(f'[INFO] Accepted insertions: {len(accepted_insertions)}; accepted deletions: {len(accepted_deletions)}')
    print(f'[INFO] Outputs: {outdir}')
    print(f' - {outdir / "report.txt"}')
    print(f' - {outdir / "reads_aa_projected_on_msa.fasta"}')
    print(f' - {outdir / "reads_nt_projected_on_msa.fasta"}')
    print(f' - {outdir / "calls.raw.vcf.gz"}')
    for dp in dps:
        print(f' - {outdir / f"consensus_cds_major_dp{dp}.fasta"}')
        print(f' - {outdir / f"consensus_cds_major_dp{dp}_indelaware.fasta"}')
    return 0


if __name__ == '__main__':
    try:
        raise SystemExit(main())
    except Exception as exc:
        print(f'[ERROR] {exc}', file=sys.stderr)
        raise
