#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Briareus - post-assembly refiner for allelic ambiguity (IUPAC)

Purpose
-------
Runs AFTER briareus_assemble_one_localref_dpmsa_v2.py, reusing the files
already produced in the SRA folder. The idea is to keep the majority
consensus exactly as it came out of the assembler and generate a new, more
conservative IUPAC consensus: only ambiguities that genuinely look like
balanced heterozygosity/allelic variation are kept.

What this script does
----------------------
For each requested DP (e.g.: 1,3,7):
  1) reads calls.filtered_dpX.vcf.gz
  2) starts from the already-generated majority consensus (consensus_cds_major_dpX.fasta)
  3) preserves insertions rescued from the MSA, low-coverage Ns, etc.
  4) replaces with IUPAC ONLY when there is balanced biallelic support
  5) writes:
       - consensus_cds_iupac_allelic_dpX.fasta
       - allelic_refine_dpX.tsv

Default criterion for calling IUPAC
-------------------------------------
  - observed DP >= 10
  - exactly 2 relevant alleles
  - each within 0.35-0.65
  - relevant alleles need a fraction >= 0.15

Everything else collapses to the majority allele.

Typical usage inside the SRA folder:
  python3 briareus_refine_allelic_from_outputs.py \
      --ref-cds ref_cds.fasta \
      --dp-thresholds 1,3,7 \
      --outdir .
"""

import argparse
import csv
import gzip
import re
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Tuple, Optional

IUPAC_2 = {
    frozenset(["A", "G"]): "R",
    frozenset(["C", "T"]): "Y",
    frozenset(["G", "C"]): "S",
    frozenset(["A", "T"]): "W",
    frozenset(["G", "T"]): "K",
    frozenset(["A", "C"]): "M",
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
                    raise ValueError(f"FASTA with more than one sequence: {path}")
                name = line[1:].split()[0]
            else:
                seq_parts.append(re.sub(r'[^A-Za-z-]', '', line).upper().replace('U', 'T'))
    if name is None:
        raise ValueError(f"FASTA without a header: {path}")
    return name, ''.join(seq_parts)


def wrap_fasta(seq: str, width: int = 70) -> str:
    return '\n'.join(seq[i:i+width] for i in range(0, len(seq), width))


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
    """
    Combines:
      - indel_variant_audit.tsv -> which INS events were accepted
      - indel_blocks_from_msa.tsv -> what the inserted sequence is (candidate_seqs)

    Returns a list [(anchor_pos, inserted_seq)].
    """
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
    """
    Converts a 1-based reference position into the 0-based index of the final
    consensus, accounting for insertions after the anchor position.
    """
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

    if sum(allele_depths.values()) == 0 and 'DP4' in info_d and alt != '.':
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


def decide_allelic_iupac(
    allele_depths: Dict[str, int],
    min_dp_for_het: int,
    min_allele_frac: float,
    het_low: float,
    het_high: float,
    prefer_N_on_multiallelic: bool = False,
):
    """
    Returns (chosen_base, label, details).
    chosen_base will be IUPAC only when there is genuine balanced support.
    Otherwise, returns the majority allele.
    """
    dp = sum(allele_depths.values())
    details = {'DP_obs': dp}

    if dp == 0:
        return 'N', 'NO_DEPTH', details

    ranked = sorted(allele_depths.items(), key=lambda x: x[1], reverse=True)
    major_base, major_dp = ranked[0]
    fracs = {b: allele_depths[b] / dp for b in allele_depths}
    present = [(b, d, fracs[b]) for (b, d) in ranked if d > 0 and fracs[b] >= min_allele_frac]

    details['major'] = (major_base, major_dp, fracs[major_base])
    details['alleles_present'] = present

    if dp < min_dp_for_het:
        return major_base, 'DP_LOW_MAJOR', details

    if len(present) == 2:
        (b1, d1, f1), (b2, d2, f2) = present[0], present[1]
        if (het_low <= f1 <= het_high) and (het_low <= f2 <= het_high):
            code = IUPAC_2.get(frozenset([b1, b2]), 'N')
            return code, 'HET_IUPAC', details
        return major_base, 'NOISY_BIALLELIC_MAJOR', details

    if len(present) >= 3:
        if prefer_N_on_multiallelic:
            return 'N', 'MULTIALLELIC_N', details
        return major_base, 'MULTIALLELIC_MAJOR', details

    return major_base, 'HOMO_MAJOR', details


def autodetect_ref() -> Optional[Path]:
    for cand in ('ref_cds.fasta', 'codon_isca.fasta'):
        p = Path(cand)
        if p.exists():
            return p
    return None


def process_one_dp(
    dp: int,
    ref_fasta: Path,
    outdir: Path,
    insertions: List[Tuple[int, str]],
    min_dp_for_het: int,
    min_allele_frac: float,
    het_low: float,
    het_high: float,
    prefer_N_on_multiallelic: bool,
):
    vcf_path = Path(f'calls.filtered_dp{dp}.vcf.gz')
    major_path = Path(f'consensus_cds_major_dp{dp}.fasta')

    if not vcf_path.exists():
        raise FileNotFoundError(f'Could not find {vcf_path}')
    if not major_path.exists():
        raise FileNotFoundError(f'Could not find {major_path}')

    ref_name, ref_seq = read_fasta_single(ref_fasta)
    major_name, major_seq = read_fasta_single(major_path)
    cleaned = list(major_seq)
    decisions = []
    n_iupac = 0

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
                # tolerates a mismatched name between VCF and ref, as long as the position exists
                pass

            pos = int(pos_s)

            # Only SNPs are considered for IUPAC ambiguity.
            if len(ref) != 1 or alt == '.':
                continue
            alts = alt.split(',')
            if any(len(a) != 1 for a in alts):
                continue

            allele_depths = extract_allele_depths(ref, alt, info, fmt, sample)
            chosen, label, details = decide_allelic_iupac(
                allele_depths=allele_depths,
                min_dp_for_het=min_dp_for_het,
                min_allele_frac=min_allele_frac,
                het_low=het_low,
                het_high=het_high,
                prefer_N_on_multiallelic=prefer_N_on_multiallelic,
            )

            idx = refpos_to_consensus_index(pos, insertions)
            if not (0 <= idx < len(cleaned)):
                raise IndexError(
                    f'Position {pos} (index {idx}) fell outside the consensus of len={len(cleaned)} '
                    f'for dp{dp}. Check the rescued insertions.'
                )

            old_base = cleaned[idx]
            if label == 'HET_IUPAC':
                cleaned[idx] = chosen
                n_iupac += 1
            else:
                # Keeps whatever already came from the majority consensus, including low-coverage Ns.
                # If the current base is A/C/G/T and diverges from the expected major allele, standardize to major.
                if old_base in ('A', 'C', 'G', 'T', 'R', 'Y', 'S', 'W', 'K', 'M'):
                    major_base = details.get('major', (old_base, 0, 0.0))[0]
                    cleaned[idx] = major_base

            dp_obs = details.get('DP_obs', 0)
            fracs = {b: (allele_depths[b] / dp_obs if dp_obs > 0 else 0.0) for b in allele_depths}
            allele_str = ','.join(
                f"{b}({allele_depths[b]};{fracs[b]:.3f})"
                for b in sorted(allele_depths, key=lambda x: allele_depths[x], reverse=True)
            ) if allele_depths else '.'

            decisions.append({
                'CHROM': chrom,
                'POS_REF': pos,
                'POS_CONS_IDX0': idx,
                'REF': ref,
                'ALT': alt,
                'CONS_BEFORE': old_base,
                'CONS_AFTER': cleaned[idx],
                'LABEL': label,
                'DP_obs': dp_obs,
                'ALLELES(depth;frac)': allele_str,
            })

    out_fasta = outdir / f'consensus_cds_iupac_allelic_dp{dp}.fasta'
    out_tsv = outdir / f'allelic_refine_dp{dp}.tsv'

    cleaned_seq = ''.join(cleaned)
    with open(out_fasta, 'w', encoding='utf-8') as out:
        out.write(
            f'>{major_name}|allelic_clean(minDPhet={min_dp_for_het},minAF={min_allele_frac},'
            f'het={het_low}-{het_high})\n'
        )
        out.write(wrap_fasta(cleaned_seq) + '\n')

    with open(out_tsv, 'w', encoding='utf-8', newline='') as rep:
        writer = csv.DictWriter(
            rep,
            fieldnames=['CHROM', 'POS_REF', 'POS_CONS_IDX0', 'REF', 'ALT', 'CONS_BEFORE', 'CONS_AFTER', 'LABEL', 'DP_obs', 'ALLELES(depth;frac)'],
            delimiter='\t'
        )
        writer.writeheader()
        writer.writerows(decisions)

    labels_count: Dict[str, int] = defaultdict(int)
    for row in decisions:
        labels_count[row['LABEL']] += 1

    print(f'[OK] dp{dp}: wrote {out_fasta.name}')
    print(f'[OK] dp{dp}: wrote {out_tsv.name}')
    print(f'[INFO] dp{dp}: total_sites={len(decisions)} kept_iupac={n_iupac} labels={dict(sorted(labels_count.items()))}')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ref-cds', default=None, help='ref_cds.fasta or codon_isca.fasta')
    ap.add_argument('--dp-thresholds', default='1,3,7', help='e.g.: 1,3,7')
    ap.add_argument('--indel-audit', default='indel_variant_audit.tsv', help='assembler file with the accepted insertions')
    ap.add_argument('--msa-blocks', default='indel_blocks_from_msa.tsv', help='assembler file with the MSA blocks/sequences')
    ap.add_argument('--outdir', default='.', help='output directory')
    ap.add_argument('--min-dp-for-het', type=int, default=10, help='minimum DP to accept heterozygosity/IUPAC')
    ap.add_argument('--min-allele-frac', type=float, default=0.15, help='minimum fraction for an allele to be considered relevant')
    ap.add_argument('--het-low', type=float, default=0.35, help='lower bound for heterozygous balance')
    ap.add_argument('--het-high', type=float, default=0.65, help='upper bound for heterozygous balance')
    ap.add_argument('--prefer-N-on-multiallelic', action='store_true', help='>=3 relevant alleles become N instead of the majority allele')
    args = ap.parse_args()

    ref = Path(args.ref_cds) if args.ref_cds else autodetect_ref()
    if ref is None or not ref.exists():
        raise SystemExit('Could not find ref_cds.fasta or codon_isca.fasta. Use --ref-cds.')

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    dps = [int(x) for x in args.dp_thresholds.split(',') if x.strip()]
    insertions = read_insertions_from_outputs(Path(args.indel_audit), Path(args.msa_blocks))
    if insertions:
        print('[INFO] Accepted insertions preserved in the coordinate mapping:')
        for pos, alt in insertions:
            print(f'  - after_ref_pos={pos} len={len(alt)} alt={alt}')
    else:
        print('[INFO] No accepted insertion found in the audit; direct ref->consensus coordinates.')

    for dp in dps:
        process_one_dp(
            dp=dp,
            ref_fasta=ref,
            outdir=outdir,
            insertions=insertions,
            min_dp_for_het=args.min_dp_for_het,
            min_allele_frac=args.min_allele_frac,
            het_low=args.het_low,
            het_high=args.het_high,
            prefer_N_on_multiallelic=args.prefer_N_on_multiallelic,
        )


if __name__ == '__main__':
    main()
