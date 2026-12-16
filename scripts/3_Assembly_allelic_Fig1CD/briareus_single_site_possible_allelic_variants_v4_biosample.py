#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Briareus - single-site variant library with plausible allelic support
(v4: 1 FASTA per variant, with names containing species + SRA + BioSample + DP + variation)

Purpose
-------
Runs AFTER briareus_assemble_one_localref_dpmsa_v2.py (and optionally after
the IUPAC refiner), to generate a library of sequences derived only from
isolated variants that look compatible with genuine allelic variation.

IMPORTANT
---------
This script does NOT reconstruct complete alleles/haplotypes.
It only generates:
  - a clean majority BASE (optional, in a separate file)
  - one sequence per candidate site, changing only that site
It never combines variants with each other.

What's new in v3
-----------------
  - reads an SRA -> species mapping file (all_names.list) OR RUN/Biosample/Organism (TSV/CSV)
  - places species, SRA, and BioSample in the FASTA filenames and header
  - adds SPECIES and SRA columns to the TSV

Expected format for all_names.list / TSV / CSV
------------------------------------------------
Preferred new format:
RUN\tBiosample\tOrganism
SRR26641700\tSRS19390861\tMyotis blythii

Old format still accepted:
SRR11515217\tMyotis lucifugus
SRR11515218\tMyotis lucifugus
...

Outputs per DP
--------------
  - variants_single_sites_allelic_dpX.tsv
  - folder: variants_single_sites_allelic_dpX_fastas/
      containing 1 FASTA per isolated variant
  - optionally: BASE_major_clean_dpX.fasta in the same folder

Default criterion for a candidate site
-----------------------------------------
  - simple SNP only
  - observed DP >= 10
  - exactly 2 relevant alleles
  - each allele with a fraction between 0.35 and 0.65
  - relevant alleles with fraction >= 0.15
"""

import argparse
import csv
import gzip
import re
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

CODON_TABLE = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L',
    'TCT':'S','TCC':'S','TCA':'S','TCG':'S',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*',
    'TGT':'C','TGC':'C','TGA':'*','TGG':'W',
    'CTT':'L','CTC':'L','CTA':'L','CTG':'L',
    'CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
    'CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M',
    'ACT':'T','ACC':'T','ACA':'T','ACG':'T',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K',
    'AGT':'S','AGC':'S','AGA':'R','AGG':'R',
    'GTT':'V','GTC':'V','GTA':'V','GTG':'V',
    'GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'GAT':'D','GAC':'D','GAA':'E','GAG':'E',
    'GGT':'G','GGC':'G','GGA':'G','GGG':'G',
}


def open_text(path: Path):
    if str(path).endswith('.gz'):
        return gzip.open(path, 'rt')
    return open(path, 'r', encoding='utf-8', errors='replace')


def read_fasta_single(path: Path) -> Tuple[str, str]:
    name = None
    seq_parts: List[str] = []
    with open(path, 'r', encoding='utf-8', errors='replace') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if name is not None:
                    raise ValueError(f'FASTA with more than one sequence: {path}')
                name = line[1:].split()[0]
            else:
                seq_parts.append(re.sub(r'[^A-Za-z-]', '', line).upper().replace('U', 'T'))
    if name is None:
        raise ValueError(f'FASTA without a header: {path}')
    return name, ''.join(seq_parts)


def write_fasta_record(name: str, seq: str, path: Path, width: int = 70) -> None:
    with open(path, 'w', encoding='utf-8') as out:
        out.write(f'>{name}\n')
        for i in range(0, len(seq), width):
            out.write(seq[i:i+width] + '\n')


def parse_info_field(info: str) -> Dict[str, str]:
    d: Dict[str, str] = {}
    if info == '.' or not info:
        return d
    for item in info.split(';'):
        if '=' in item:
            k, v = item.split('=', 1)
            d[k] = v
        else:
            d[item] = 'True'
    return d


def parse_format_sample(fmt: str, sample: str) -> Dict[str, str]:
    if fmt == '.' or sample == '.':
        return {}
    keys = fmt.split(':')
    vals = sample.split(':')
    return {k: v for k, v in zip(keys, vals)}


def read_insertions_from_outputs(audit_path: Optional[Path], msa_blocks_path: Optional[Path]) -> List[Tuple[int, str]]:
    accepted_pos = set()
    if audit_path is not None and audit_path.exists():
        with open(audit_path, 'r', encoding='utf-8', errors='replace') as f:
            reader = csv.DictReader(f, delimiter='\t')
            for row in reader:
                typ = (row.get('type') or '').strip().upper()
                status = (row.get('status') or '').strip().lower()
                pos_s = (row.get('pos') or '').strip()
                if typ == 'INS' and status.startswith('accept') and pos_s:
                    accepted_pos.add(int(pos_s))

    if not accepted_pos:
        return []

    seq_by_anchor: Dict[int, str] = {}
    if msa_blocks_path is not None and msa_blocks_path.exists():
        with open(msa_blocks_path, 'r', encoding='utf-8', errors='replace') as f:
            reader = csv.DictReader(f, delimiter='\t')
            for row in reader:
                block_type = (row.get('block_type') or '').strip()
                anchor_s = (row.get('ref_anchor_left') or '').strip()
                candidate = (row.get('candidate_seqs') or '').strip().upper()
                if block_type != 'insertion_block' or not anchor_s or not candidate:
                    continue
                seq_by_anchor[int(anchor_s)] = candidate

    insertions: List[Tuple[int, str]] = []
    for pos in sorted(accepted_pos):
        alt = seq_by_anchor.get(pos)
        if alt:
            insertions.append((pos, alt))
    return insertions


def refpos_to_consensus_index(ref_pos: int, insertions: List[Tuple[int, str]]) -> int:
    shift = 0
    for anchor, ins in insertions:
        if anchor < ref_pos:
            shift += len(ins)
    return (ref_pos - 1) + shift


def extract_allele_depths(ref: str, alt: str, info: str, fmt: Optional[str], sample: Optional[str]) -> Dict[str, int]:
    info_d = parse_info_field(info)
    allele_depths: Dict[str, int] = defaultdict(int)

    if fmt and sample:
        fs = parse_format_sample(fmt, sample)
        if 'AD' in fs and fs['AD'] not in ('.', ''):
            try:
                ad = [int(x) if x != '.' else 0 for x in fs['AD'].split(',')]
                bases = [ref] + alt.split(',')
                for b, d in zip(bases, ad):
                    b = b.upper()
                    if b in ('A', 'C', 'G', 'T'):
                        allele_depths[b] += d
            except ValueError:
                pass

    if sum(allele_depths.values()) == 0 and alt != '.':
        if 'DP4' in info_d:
            try:
                dp4 = [int(x) for x in info_d['DP4'].split(',')]
                if len(dp4) == 4:
                    allele_depths[ref.upper()] += dp4[0] + dp4[1]
                    alt1 = alt.split(',')[0].upper()
                    if alt1 in ('A', 'C', 'G', 'T'):
                        allele_depths[alt1] += dp4[2] + dp4[3]
            except ValueError:
                pass

    return dict(allele_depths)


def classify_possible_allelic_site(
    allele_depths: Dict[str, int],
    min_dp: int,
    min_allele_frac: float,
    het_low: float,
    het_high: float,
) -> Tuple[bool, str, Optional[Tuple[str, str, int, float, int, float]]]:
    dp = sum(allele_depths.values())
    if dp == 0:
        return False, 'NO_DEPTH', None
    if dp < min_dp:
        return False, 'DP_LOW', None

    ranked = sorted(allele_depths.items(), key=lambda x: x[1], reverse=True)
    fracs = {b: allele_depths[b] / dp for b in allele_depths}
    present = [(b, d, fracs[b]) for (b, d) in ranked if d > 0 and fracs[b] >= min_allele_frac]

    if len(present) != 2:
        if len(present) >= 3:
            return False, 'MULTIALLELIC', None
        return False, 'NOT_BIALLELIC', None

    (b1, d1, f1), (b2, d2, f2) = present
    if (het_low <= f1 <= het_high) and (het_low <= f2 <= het_high):
        return True, 'POSSIBLE_ALLELIC_SINGLE_SITE', (b1, b2, d1, f1, d2, f2)
    return False, 'UNBALANCED_BIALLELIC', None


def translate_codon(codon: str) -> str:
    if len(codon) != 3:
        return 'X'
    if any(b not in 'ACGT' for b in codon):
        return 'X'
    return CODON_TABLE.get(codon, 'X')


def codon_context(seq: str, pos1: int) -> Tuple[Optional[int], Optional[int], Optional[str], Optional[str], Optional[int]]:
    idx = pos1 - 1
    codon_start = (idx // 3) * 3
    codon_end = codon_start + 3
    if codon_end > len(seq):
        return None, None, None, None, None
    codon = seq[codon_start:codon_end]
    codon_pos = (idx % 3) + 1
    codon_number = (codon_start // 3) + 1
    aa = translate_codon(codon)
    return codon_number, codon_pos, codon, aa, codon_start


def autodetect_ref(workdir: Path) -> Optional[Path]:
    for p in (workdir / 'ref_cds.fasta', workdir / 'codon_isca.fasta'):
        if p.exists():
            return p
    return None


def parse_dp_list(s: str) -> List[int]:
    out = []
    for x in s.split(','):
        x = x.strip()
        if x:
            out.append(int(x))
    return out


def sanitize_filename(name: str) -> str:
    return re.sub(r'[^A-Za-z0-9._-]+', '_', name)


def normalize_species_name(species: str) -> str:
    species = re.sub(r'\s+', ' ', species.strip())
    return species


def species_for_filename(species: str) -> str:
    return sanitize_filename(normalize_species_name(species).replace(' ', '_'))


def normalize_column_name(col: str) -> str:
    return re.sub(r'[^a-z0-9]', '', col.strip().lower())


def load_sra_species_map(path: Optional[Path]) -> Dict[str, Tuple[str, str]]:
    """Loads the RUN -> (Organism, Biosample) mapping.

    Accepts the preferred new format:
        RUN<TAB>Biosample<TAB>Organism

    Also keeps compatibility with the old format:
        RUN<TAB>Organism
    """
    mapping: Dict[str, Tuple[str, str]] = {}
    if path is None:
        return mapping

    with open(path, 'r', encoding='utf-8-sig', errors='replace', newline='') as f:
        lines = [line for line in f if line.strip()]

    if not lines:
        return mapping

    first = lines[0].rstrip('\n\r')
    delimiter = '\t' if '\t' in first else ','
    first_cols = [normalize_column_name(c) for c in first.split(delimiter)]
    has_header = (
        'run' in first_cols
        and ('organism' in first_cols or 'species' in first_cols)
    )

    if has_header:
        reader = csv.DictReader(lines, delimiter=delimiter)
        if reader.fieldnames is None:
            return mapping

        colmap = {normalize_column_name(c): c for c in reader.fieldnames}
        run_col = colmap.get('run')
        organism_col = colmap.get('organism') or colmap.get('species')
        biosample_col = colmap.get('biosample') or colmap.get('biosamples')

        if run_col is None or organism_col is None:
            raise ValueError(
                f'Invalid header in {path}. Expected: RUN, Biosample, Organism. '
                f'Found: {reader.fieldnames}'
            )

        for lineno, row in enumerate(reader, start=2):
            sra = (row.get(run_col) or '').strip().upper()
            species = (row.get(organism_col) or '').strip()
            biosample = (row.get(biosample_col) or '').strip() if biosample_col else 'Unknown_BioSample'

            if not sra:
                raise ValueError(f'Empty SRA/RUN in {path} (line {lineno})')
            if not species:
                raise ValueError(f'Empty Species/Organism in {path} (line {lineno})')
            if not biosample:
                biosample = 'Unknown_BioSample'

            mapping[sra] = (normalize_species_name(species), sanitize_filename(biosample))
        return mapping

    # Compatibility with the old format: RUN + species
    for lineno, raw in enumerate(lines, start=1):
        line = raw.strip('\n')
        parts = re.split(r'\t+|\s{2,}', line.strip())
        if len(parts) < 2:
            parts = line.strip().split(maxsplit=1)
        if len(parts) < 2:
            raise ValueError(f'Invalid line in {path} (line {lineno}): {raw!r}')
        sra = parts[0].strip().upper()
        species = parts[1].strip()
        if not sra:
            raise ValueError(f'Empty SRA in {path} (line {lineno})')
        if not species:
            raise ValueError(f'Empty species in {path} (line {lineno})')
        mapping[sra] = (normalize_species_name(species), 'Unknown_BioSample')

    return mapping


def infer_sra_id(workdir: Path, explicit_sra: Optional[str]) -> str:
    if explicit_sra:
        return explicit_sra.strip()

    candidates = [workdir.name, workdir.resolve().name, workdir.parent.name]
    for cand in candidates:
        m = re.search(r'(SRR\d+|ERR\d+|DRR\d+)', cand, flags=re.IGNORECASE)
        if m:
            return m.group(1).upper()
    raise ValueError('Could not infer the SRA from the folder name. Provide --sra explicitly.')


def resolve_species_and_biosample(
    sra: str,
    sra_species_map: Dict[str, Tuple[str, str]],
    explicit_species: Optional[str],
) -> Tuple[str, str]:
    biosample = sra_species_map[sra][1] if sra in sra_species_map else 'Unknown_BioSample'

    if explicit_species:
        return normalize_species_name(explicit_species), biosample
    if sra in sra_species_map:
        return sra_species_map[sra][0], biosample
    return 'Unknown_species', biosample


def process_dp(
    dp: int,
    workdir: Path,
    ref_name: str,
    sra_id: str,
    species: str,
    biosample: str,
    base_major_path: Path,
    vcf_path: Path,
    insertions: List[Tuple[int, str]],
    min_dp: int,
    min_allele_frac: float,
    het_low: float,
    het_high: float,
    write_base: bool,
) -> Tuple[int, Counter, Path, Path]:
    _, base_seq = read_fasta_single(base_major_path)
    species_slug = species_for_filename(species)
    biosample_slug = sanitize_filename(biosample)
    seq_name_prefix = sanitize_filename(f'{species_slug}_{sra_id}_{biosample_slug}')

    fasta_dir = workdir / f'variants_single_sites_allelic_dp{dp}_fastas'
    fasta_dir.mkdir(parents=True, exist_ok=True)

    report_rows: List[List[str]] = [[
        'SPECIES', 'SRA', 'CHROM', 'REF_POS', 'CONS_POS', 'DP', 'MAJOR', 'MINOR',
        'MAJOR_DEPTH', 'MAJOR_FRAC', 'MINOR_DEPTH', 'MINOR_FRAC',
        'CODON_NUM', 'CODON_POS', 'CODON_BASE', 'CODON_VAR',
        'AA_BASE', 'AA_VAR', 'AA_CHANGE', 'LABEL', 'FASTA_FILE', 'FASTA_HEADER'
    ]]

    label_counts: Counter = Counter()
    emitted = 0

    if write_base:
        base_header = f'{seq_name_prefix}_dp{dp}_BASE_major_clean'
        base_file = fasta_dir / sanitize_filename(f'{seq_name_prefix}_dp{dp}_BASE_major_clean.fasta')
        write_fasta_record(base_header, base_seq, base_file)

    with open_text(vcf_path) as f:
        for line in f:
            if not line or line.startswith('#'):
                continue
            cols = line.rstrip('\n').split('\t')
            if len(cols) < 8:
                continue
            chrom, pos_s, _id, ref, alt, qual, flt, info = cols[:8]
            fmt = cols[8] if len(cols) >= 9 else None
            sample = cols[9] if len(cols) >= 10 else None

            if chrom != ref_name:
                continue
            pos = int(pos_s)

            if len(ref) != 1 or alt == '.':
                label_counts['NON_SNP_SKIPPED'] += 1
                continue
            alts = alt.split(',')
            if any(len(a) != 1 for a in alts):
                label_counts['NON_SNP_SKIPPED'] += 1
                continue

            allele_depths = extract_allele_depths(ref, alt, info, fmt, sample)
            is_candidate, label, details = classify_possible_allelic_site(
                allele_depths=allele_depths,
                min_dp=min_dp,
                min_allele_frac=min_allele_frac,
                het_low=het_low,
                het_high=het_high,
            )
            label_counts[label] += 1
            if not is_candidate or details is None:
                continue

            major_base, minor_base, major_depth, major_frac, minor_depth, minor_frac = details
            cons_idx = refpos_to_consensus_index(pos, insertions)
            if cons_idx < 0 or cons_idx >= len(base_seq):
                label_counts['CONS_INDEX_OUT_OF_RANGE'] += 1
                continue

            base_at_site = base_seq[cons_idx].upper()
            if base_at_site not in ('A', 'C', 'G', 'T', 'N'):
                label_counts['BASE_NON_ACGTN'] += 1
            if base_at_site in ('A', 'C', 'G', 'T') and base_at_site != major_base:
                label_counts['BASE_MAJOR_MISMATCH'] += 1

            seq_minor = list(base_seq)
            seq_minor[cons_idx] = minor_base
            seq_minor_s = ''.join(seq_minor)

            codon_num, codon_pos, codon_base, aa_base, codon_start = codon_context(base_seq, cons_idx + 1)
            if codon_start is None or codon_base is None:
                codon_var = 'NA'
                aa_var = 'NA'
                aa_change = 'NA'
            else:
                codon_var = seq_minor_s[codon_start:codon_start+3]
                aa_var = translate_codon(codon_var)
                if aa_base == 'X' or aa_var == 'X':
                    aa_change = 'UNKNOWN'
                else:
                    aa_change = 'SYN' if aa_base == aa_var else 'NON_SYN'

            fasta_header = (
                f'{seq_name_prefix}_dp{dp}_refpos{pos}_conspos{cons_idx+1}_'
                f'{major_base}_to_{minor_base}_codon{codon_num if codon_num is not None else "NA"}_{aa_change}'
            )
            fasta_filename = sanitize_filename(
                f'{seq_name_prefix}_dp{dp}_refpos{pos}_conspos{cons_idx+1}_'
                f'{major_base}_to_{minor_base}_codon{codon_num if codon_num is not None else "NA"}_'
                f'{aa_change}.fasta'
            )
            fasta_path = fasta_dir / fasta_filename
            write_fasta_record(fasta_header, seq_minor_s, fasta_path)
            emitted += 1

            report_rows.append([
                species,
                sra_id,
                ref_name,
                str(pos),
                str(cons_idx + 1),
                str(sum(allele_depths.values())),
                major_base,
                minor_base,
                str(major_depth),
                f'{major_frac:.3f}',
                str(minor_depth),
                f'{minor_frac:.3f}',
                'NA' if codon_num is None else str(codon_num),
                'NA' if codon_pos is None else str(codon_pos),
                codon_base if codon_base is not None else 'NA',
                codon_var,
                aa_base if aa_base is not None else 'NA',
                aa_var,
                aa_change,
                label,
                fasta_filename,
                fasta_header,
            ])

    report_out = workdir / f'variants_single_sites_allelic_dp{dp}.tsv'
    with open(report_out, 'w', encoding='utf-8', newline='') as rep:
        writer = csv.writer(rep, delimiter='\t')
        writer.writerows(report_rows)

    return emitted, label_counts, fasta_dir, report_out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument('--ref-cds', dest='ref_cds', default=None,
                    help='Reference FASTA (1 contig). If omitted, tries ref_cds.fasta then codon_isca.fasta')
    ap.add_argument('--all-names-list', default=None,
                    help='File with the old SRA -> species mapping, or a TSV/CSV with RUN, Biosample, Organism')
    ap.add_argument('--sra', default=None,
                    help='Explicit SRA. If omitted, tries to infer it from the folder name.')
    ap.add_argument('--species', default=None,
                    help='Explicit species. If omitted, uses --all-names-list. If not found, uses Unknown_species.')
    ap.add_argument('--dp-thresholds', default='1,3,7',
                    help='List of DPs to process, e.g.: 1,3,7')
    ap.add_argument('--outdir', default='.', help='Working directory / SRA folder')
    ap.add_argument('--min-dp', type=int, default=10,
                    help='Minimum observed DP to consider a site as plausibly allelic')
    ap.add_argument('--min-allele-frac', type=float, default=0.15)
    ap.add_argument('--het-low', type=float, default=0.35)
    ap.add_argument('--het-high', type=float, default=0.65)
    ap.add_argument('--no-base-fasta', action='store_true',
                    help='Does not write the BASE_major_clean_dpX.fasta file inside the variants folder.')
    args = ap.parse_args()

    workdir = Path(args.outdir).resolve()
    ref_path = Path(args.ref_cds).resolve() if args.ref_cds else autodetect_ref(workdir)
    if ref_path is None or not ref_path.exists():
        raise FileNotFoundError('Could not find ref_cds.fasta/codon_isca.fasta and --ref-cds was not provided.')

    names_path = Path(args.all_names_list).resolve() if args.all_names_list else None
    sra_species_map = load_sra_species_map(names_path)
    sra_id = infer_sra_id(workdir, args.sra)
    species, biosample = resolve_species_and_biosample(sra_id, sra_species_map, args.species)

    ref_name, _ = read_fasta_single(ref_path)
    dp_values = parse_dp_list(args.dp_thresholds)

    insertions = read_insertions_from_outputs(
        workdir / 'indel_variant_audit.tsv',
        workdir / 'indel_blocks_from_msa.tsv',
    )
    if insertions:
        print('[INFO] Accepted insertions preserved in the coordinate mapping:')
        for anchor, alt in insertions:
            print(f'  - after_ref_pos={anchor} len={len(alt)} alt={alt}')

    print(f'[INFO] SRA = {sra_id}')
    print(f'[INFO] BioSample = {biosample}')
    print(f'[INFO] Species = {species}')

    for dp in dp_values:
        base_major_path = workdir / f'consensus_cds_major_dp{dp}.fasta'
        vcf_path = workdir / f'calls.filtered_dp{dp}.vcf.gz'

        if not base_major_path.exists():
            print(f'[WARN] dp{dp}: missing {base_major_path.name}; skipping.')
            continue
        if not vcf_path.exists():
            print(f'[WARN] dp{dp}: missing {vcf_path.name}; skipping.')
            continue

        emitted, label_counts, fasta_dir, report_out = process_dp(
            dp=dp,
            workdir=workdir,
            ref_name=ref_name,
            sra_id=sra_id,
            species=species,
            biosample=biosample,
            base_major_path=base_major_path,
            vcf_path=vcf_path,
            insertions=insertions,
            min_dp=args.min_dp,
            min_allele_frac=args.min_allele_frac,
            het_low=args.het_low,
            het_high=args.het_high,
            write_base=not args.no_base_fasta,
        )
        print(f'[OK] dp{dp}: FASTA folder = {fasta_dir.name}')
        print(f'[OK] dp{dp}: report = {report_out.name}')
        print(f'[INFO] dp{dp}: single-site possible allelic variants={emitted}; labels={dict(label_counts)}')


if __name__ == '__main__':
    main()
