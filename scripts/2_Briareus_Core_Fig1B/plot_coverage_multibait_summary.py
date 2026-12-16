#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import csv
import math
import argparse
from collections import OrderedDict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def safe_int(x, default=0):
    try:
        return int(float(x))
    except Exception:
        return default


def safe_float(x, default=0.0):
    try:
        return float(x)
    except Exception:
        return default


# -------- FASTA: qseqid -> comprimento real --------

def read_fasta_lengths(fasta_path):
    """
    Retorna dict: {header_id: length}
    header_id = primeiro token após '>' até espaço (mesmo padrão do BLAST qseqid).
    """
    lengths = {}
    cur_id = None
    cur_len = 0

    with open(fasta_path, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_id is not None:
                    lengths[cur_id] = cur_len
                cur_id = line[1:].split()[0]
                cur_len = 0
            else:
                cur_len += len(line)

    if cur_id is not None:
        lengths[cur_id] = cur_len

    return lengths


# -------- LRU cache (fresh write) --------

class LRUFileCache:
    def __init__(self, max_open=128):
        self.max_open = max_open
        self.handles = OrderedDict()
        self.seen = set()

    def get(self, path):
        if path in self.handles:
            self.handles.move_to_end(path)
            return self.handles[path]

        os.makedirs(os.path.dirname(path), exist_ok=True)
        mode = "w" if path not in self.seen else "a"
        f = open(path, mode, newline="")
        self.seen.add(path)

        self.handles[path] = f
        self.handles.move_to_end(path)

        if len(self.handles) > self.max_open:
            _, old_f = self.handles.popitem(last=False)
            old_f.close()

        return f

    def close_all(self):
        for f in self.handles.values():
            try:
                f.close()
            except Exception:
                pass
        self.handles.clear()


# -------- Split streaming por SRA --------

def split_summary_all_by_sra(summary_all_hits_tsv, tmp_dir, max_open=128):
    """
    Cria tmp/<SRA>.tsv com colunas mínimas:
    qseqid  qstart  qend  bitscore
    """
    cache = LRUFileCache(max_open=max_open)
    try:
        with open(summary_all_hits_tsv, newline="") as f:
            reader = csv.reader(f, delimiter="\t")
            header = next(reader, None)
            if not header:
                return

            idx = {name: i for i, name in enumerate(header)}
            needed = ["sra", "qseqid", "qstart", "qend", "bitscore"]
            missing = [k for k in needed if k not in idx]
            if missing:
                raise ValueError(f"Header faltando: {missing}\nHeader={header}")

            for row in reader:
                if not row:
                    continue

                sra = row[idx["sra"]].strip()
                if not sra:
                    continue

                qseqid = row[idx["qseqid"]].strip()
                qstart = safe_int(row[idx["qstart"]])
                qend   = safe_int(row[idx["qend"]])
                bits   = safe_float(row[idx["bitscore"]])

                a = min(qstart, qend)
                b = max(qstart, qend)
                if b <= a:
                    continue

                out_path = os.path.join(tmp_dir, f"{sra}.tsv")
                fh = cache.get(out_path)
                w = csv.writer(fh, delimiter="\t")
                w.writerow([qseqid, a, b, bits])
    finally:
        cache.close_all()


# -------- Plot --------

def compute_bin_size(qlen, target_bins=400, min_bin=5):
    if qlen <= 0:
        return min_bin
    bin_size = max(min_bin, int(qlen / max(1, target_bins)))
    for step in [5, 10, 20, 25, 50, 100, 200]:
        if bin_size <= step:
            return step
    return bin_size


def coverage_bins(intervals, qlen, bin_size):
    n_bins = int(math.ceil(qlen / bin_size))
    cov = [0] * n_bins
    for a, b, _bits in intervals:
        i0 = max(0, int((a - 1) // bin_size))
        i1 = min(n_bins - 1, int((b - 1) // bin_size))
        for i in range(i0, i1 + 1):
            cov[i] += 1
    xs = [(i + 0.5) * bin_size for i in range(n_bins)]
    return xs, cov


def plot_sra_querytrack(isca_name, sra, intervals, qlen_fasta, out_png,
                        draw_limit=250, top_draw=120,
                        label_threshold=20, target_bins=400):
    """
    qlen_fasta = comprimento REAL da proteína (multi_isca.fasta)
    """
    n_hits = len(intervals)

    fig_h = 7.0 if n_hits <= draw_limit else 5.0
    fig, ax = plt.subplots(figsize=(11.0, fig_h))
    ax.set_title(f"{sra} - {isca_name} (qlen={qlen_fasta})")

    # clamp (caso algum qstart/qend ultrapasse por erro)
    clamped = []
    for a, b, bits in intervals:
        a2 = max(1, min(a, qlen_fasta))
        b2 = max(1, min(b, qlen_fasta))
        if b2 <= a2:
            continue
        clamped.append((a2, b2, bits))
    intervals = clamped
    n_hits = len(intervals)
    if n_hits == 0:
        plt.close(fig)
        return

    if n_hits <= draw_limit:
        intervals_sorted = sorted(intervals, key=lambda t: (t[0], -(t[1]-t[0]), -t[2]))
        y = 0
        for a, b, _bits in intervals_sorted:
            ax.hlines(y, a, b, linewidth=3)
            y -= 1
        ax.set_ylim(y - 2, 2)
        ax.set_ylabel("Hits")
        ax.set_xlabel("Posição na isca (aa)")
        ax.set_xlim(1, qlen_fasta)

        fig.tight_layout()
        fig.savefig(out_png, dpi=200)
        plt.close(fig)
        return

    # modo resumo (densidade) + top hits
    bin_size = compute_bin_size(qlen_fasta, target_bins=target_bins, min_bin=5)
    xs, cov = coverage_bins(intervals, qlen_fasta, bin_size)

    ax.plot(xs, cov, linewidth=1.2)
    ax.set_xlabel("Posição na isca (aa)")
    ax.set_ylabel(f"Hits por {bin_size} aa")
    ax.set_xlim(1, qlen_fasta)

    if len(cov) >= 3:
        for i in range(1, len(cov) - 1):
            if cov[i] >= label_threshold and cov[i] >= cov[i-1] and cov[i] >= cov[i+1]:
                ax.text(xs[i], cov[i], f"{cov[i]} hits", ha="center", va="bottom", fontsize=9)

    top = sorted(intervals, key=lambda t: -t[2])[:top_draw]
    ax2 = ax.inset_axes([0.0, -0.46, 1.0, 0.40])
    ax2.set_xlim(1, qlen_fasta)
    ax2.set_ylim(-len(top) - 2, 2)
    ax2.set_xlabel("Posição na isca (aa)")
    ax2.set_ylabel(f"Top {len(top)} hits")
    ax2.set_yticks([])

    y = 0
    for a, b, _bits in sorted(top, key=lambda t: (t[0], -t[2])):
        ax2.hlines(y, a, b, linewidth=2)
        y -= 1

    fig.subplots_adjust(bottom=0.32)
    fig.tight_layout()
    fig.savefig(out_png, dpi=200)
    plt.close(fig)


# -------- Top SRAs (opcional) --------

def read_top_sras(summary_per_sra_tsv, top_n):
    if top_n is None or top_n <= 0:
        return None
    sras = []
    with open(summary_per_sra_tsv, newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader, None)
        if not header:
            return None
        idx = {name: i for i, name in enumerate(header)}
        need = ["sra", "n_hits", "max_length", "max_bitscore"]
        if not all(k in idx for k in need):
            return None
        for row in reader:
            if not row:
                continue
            sra = row[idx["sra"]]
            nh = safe_int(row[idx["n_hits"]])
            ml = safe_int(row[idx["max_length"]])
            mb = safe_float(row[idx["max_bitscore"]])
            sras.append((sra, nh, ml, mb))
    sras.sort(key=lambda t: (-t[1], -t[2], -t[3]))
    return set([t[0] for t in sras[:top_n]])


def process_isca(isca_dir, out_dir, fasta_lengths,
                 top_sras=0, draw_limit=250, top_draw=120,
                 label_threshold=20, target_bins=400,
                 max_open=128):
    isca_name = os.path.basename(isca_dir.rstrip("/"))
    summary_all = os.path.join(isca_dir, "summary_all_hits.tsv")
    summary_per = os.path.join(isca_dir, "summary_per_SRA.tsv")

    if not os.path.exists(summary_all):
        print(f"[SKIP] {isca_name}: sem summary_all_hits.tsv")
        return

    if isca_name not in fasta_lengths:
        print(f"[SKIP] {isca_name}: não achei no FASTA (qseqid)")
        return

    qlen_fasta = fasta_lengths[isca_name]

    sra_keep = None
    if top_sras and top_sras > 0 and os.path.exists(summary_per):
        sra_keep = read_top_sras(summary_per, top_sras)

    tmp_dir = os.path.join(isca_dir, "_tmp_by_sra")
    os.makedirs(tmp_dir, exist_ok=True)

    # split fresh (o cache abre 'w' na primeira vez)
    split_summary_all_by_sra(summary_all, tmp_dir, max_open=max_open)

    os.makedirs(out_dir, exist_ok=True)

    n_plots = 0
    for fn in sorted(os.listdir(tmp_dir)):
        if not fn.endswith(".tsv"):
            continue
        sra = fn[:-4]
        if sra_keep is not None and sra not in sra_keep:
            continue

        path = os.path.join(tmp_dir, fn)
        intervals = []
        with open(path, newline="") as f:
            reader = csv.reader(f, delimiter="\t")
            for row in reader:
                if len(row) < 4:
                    continue
                qseqid = row[0]
                if qseqid != isca_name:
                    continue
                a = safe_int(row[1])
                b = safe_int(row[2])
                bits = safe_float(row[3])
                if b <= a:
                    continue
                intervals.append((a, b, bits))

        if not intervals:
            continue

        out_png = os.path.join(out_dir, f"{sra}__{isca_name}.png")
        plot_sra_querytrack(
            isca_name=isca_name,
            sra=sra,
            intervals=intervals,
            qlen_fasta=qlen_fasta,
            out_png=out_png,
            draw_limit=draw_limit,
            top_draw=top_draw,
            label_threshold=label_threshold,
            target_bins=target_bins
        )
        n_plots += 1

    print(f"[OK] {isca_name}: {n_plots} plots em {out_dir} (qlen_fasta={qlen_fasta})")


def main():
    ap = argparse.ArgumentParser(description="Plot multi-isca no eixo da ISCA (aa), usando comprimento REAL do FASTA.")
    ap.add_argument("--analise_dir", default="analise_tblastn_multi")
    ap.add_argument("--out_dir", default="plots_querytrack_v3")
    ap.add_argument("--fasta", default="multi_isca.fasta", help="FASTA com as iscas (default: multi_isca.fasta)")
    ap.add_argument("--top_sras", type=int, default=0, help="Top N SRAs por isca (0=todos; default=0, sem limite)")
    ap.add_argument("--draw_limit", type=int, default=250)
    ap.add_argument("--top_draw", type=int, default=120)
    ap.add_argument("--label_threshold", type=int, default=20)
    ap.add_argument("--target_bins", type=int, default=400)
    ap.add_argument("--max_open", type=int, default=128)
    args = ap.parse_args()

    if not os.path.exists(args.fasta):
        raise SystemExit(f"FASTA não encontrado: {args.fasta}")
    if not os.path.isdir(args.analise_dir):
        raise SystemExit(f"Diretório não encontrado: {args.analise_dir}")

    fasta_lengths = read_fasta_lengths(args.fasta)
    os.makedirs(args.out_dir, exist_ok=True)

    for name in sorted(os.listdir(args.analise_dir)):
        isca_path = os.path.join(args.analise_dir, name)
        if not os.path.isdir(isca_path):
            continue
        out_isca = os.path.join(args.out_dir, name)
        process_isca(
            isca_dir=isca_path,
            out_dir=out_isca,
            fasta_lengths=fasta_lengths,
            top_sras=args.top_sras if args.top_sras > 0 else 0,
            draw_limit=args.draw_limit,
            top_draw=args.top_draw,
            label_threshold=args.label_threshold,
            target_bins=args.target_bins,
            max_open=args.max_open
        )


if __name__ == "__main__":
    main()

