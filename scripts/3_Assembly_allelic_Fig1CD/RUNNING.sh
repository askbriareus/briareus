

python3 fetch_sra_metadata_full_retry.py good_sras_70pct.txt saida.csv \
  --rounds 10 \
  --attempts-per-round 4 \
  --retry-wait 2 \
  --email seu.email@exemplo.com


python3 fetch_biosample_details_retry_verbose.py \
  --csv saida.csv \
  --out biosample \
  --email seu.email@exemplo.com \
  --rounds 5 \
  --http-retries 4

 
python3  briareus_build_names_and_biosample_tables.py


