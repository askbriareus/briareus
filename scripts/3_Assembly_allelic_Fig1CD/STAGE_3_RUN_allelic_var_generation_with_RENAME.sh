for m in $(cat /home/naiad/alinha/ACE2_SRAS_Montagens/chiroptera/Emballurinidae/pramontar.list)
do
    cd /home/naiad/alinha/ACE2_SRAS_Montagens/chiroptera/Emballurinidae/ACE2_Myotis_lucifugus_XP_023609437/${m}/


  python3 /home/naiad/alinha/ACE2_SRAS_Montagens/chiroptera/Emballurinidae/briareus_single_site_possible_allelic_variants_v4_biosample.py \
    --ref-cds ref_cds.fasta \
    --all-names-list /home/naiad/alinha/ACE2_SRAS_Montagens/chiroptera/Emballurinidae/TODOS_Myotis_names_versao_FINAL.tsv \
    --dp-thresholds 1,3,7 \
    --het-low 0.45 \
    --het-high 0.55 \
    --outdir .

done


