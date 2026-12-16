for m in $(cat /home/naiad/alinha/ACE2_SRAS_Montagens/chiroptera/Emballurinidae/pramontar.list)
do
    cd /home/naiad/alinha/ACE2_SRAS_Montagens/chiroptera/Emballurinidae/ACE2_Myotis_lucifugus_XP_023609437/${m}/

  python3 /home/naiad/alinha/ACE2_SRAS_Montagens/chiroptera/Emballurinidae/briareus_refine_allelic_from_outputs.py \
    --ref-cds ref_cds.fasta \
    --dp-thresholds 1,3,7 \
    --het-low 0.45 \
    --het-high 0.55 \
    --outdir .

done

