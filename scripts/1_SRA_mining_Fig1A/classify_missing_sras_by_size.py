#!/usr/bin/env python3
import os

# >>>>> EDIT HERE: directories where the .sra files are located across your 3 HDDs <<<<<
BASE_DIRS = [
      "/media/naiad/Gangotri/VESPER_GBoutP2/_sracache_only",
      "/media/naiad/Allahabad/VESPER_GBoutP3/_sracache_only",
]

# Factor used to estimate the FASTQ size from the .sra size
# (3x is a conservative and reasonable guess)
FASTQ_FACTOR = 3.0

# Thresholds (in GB) for classification by estimated FASTQ size
# You can adjust these later if needed
LIMIT_GB_MINI = 15   # MINI: <15 GB
LIMIT_GB_MEDIO   = 40   # 15-40   -> MEDIUM
LIMIT_GB_GRANDE  = 80   # 40-80   -> LARGE
# >= 80 GB       -> GIANT

OUT_TSV = "sras_sizes_classificados.tsv"


def classificar_fastq_size(fastq_gb: float) -> str:
    """Classifies the estimated FASTQ size into size classes."""
    if fastq_gb < LIMIT_GB_MINI:
        return "MINI"
    elif fastq_gb < LIMIT_GB_MEDIO:
        return "MEDIO"
    elif fastq_gb < LIMIT_GB_GRANDE:
        return "GRANDE"
    else:
        return "GIGANTE"


def encontrar_sras(base_dirs):
    """Walks the base directories and returns a list of (sra_id, full_path)."""
    sras = []
    for base in base_dirs:
        if not os.path.isdir(base):
            print(f"[WARNING] Directory does not exist or is not a directory: {base}")
            continue
        print(f"[INFO] Scanning: {base}")
        for root, dirs, files in os.walk(base):
            for fname in files:
                if fname.endswith(".sra"):
                    full_path = os.path.join(root, fname)
                    # try to extract the SRA ID from the filename, e.g.: SRR20812422.sra
                    sra_id = fname
                    if fname.endswith(".sra"):
                        sra_id = fname[:-4]
                    sras.append((sra_id, full_path))
    return sras


def main():
    sras = encontrar_sras(BASE_DIRS)
    print(f"[INFO] Found {len(sras)} .sra files.")

    if not sras:
        print("[ERROR] No .sra files found. Check BASE_DIRS.")
        return

    # Lists per class
    classes = {
        "MINI": [],
        "MEDIO": [],
        "GRANDE": [],
        "GIGANTE": [],
    }

    # Open the overall output TSV
    with open(OUT_TSV, "w") as f_out:
        # header
        f_out.write("sra_id\tpath\tsize_bytes\tsize_GB\tfastq_est_GB\tclass\n")

        for sra_id, full_path in sras:
            try:
                size_bytes = os.path.getsize(full_path)
            except OSError as e:
                print(f"[WARNING] Could not read size of {full_path}: {e}")
                continue

            size_gb = size_bytes / (1024**3)
            fastq_est_gb = size_gb * FASTQ_FACTOR
            classe = classificar_fastq_size(fastq_est_gb)

            f_out.write(
                f"{sra_id}\t{full_path}\t{size_bytes}\t{size_gb:.3f}\t{fastq_est_gb:.3f}\t{classe}\n"
            )

            if classe in classes:
                classes[classe].append(sra_id)
            else:
                classes[classe] = [sra_id]

    print(f"[OK] Overall table written to: {OUT_TSV}")

    # Write per-class lists
    for classe, lista_sras in classes.items():
        out_list = f"sras_{classe.lower()}.txt"
        with open(out_list, "w") as f_list:
            for sra_id in sorted(lista_sras):
                f_list.write(sra_id + "\n")
        print(f"[OK] Class {classe}: {len(lista_sras)} SRAs -> {out_list}")


if __name__ == "__main__":
    main()
