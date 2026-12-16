for m in $(cat /home/naiad/alinha/ACE2_SRAS_Montagens/chiroptera/Emballurinidae/pramontar.list)
do
    cd /home/naiad/alinha/ACE2_SRAS_Montagens/chiroptera/Emballurinidae/ACE2_Myotis_lucifugus_XP_023609437/${m}/

  python3 /home/naiad/alinha/ACE2_SRAS_Montagens/chiroptera/Emballurinidae/briareus_assemble_tblastn_guided_v2A.py \
  --msa CDS_aligned.fasta \
  --anchor-id UJP38391_Taphozous_melanopogon \
  --hits ${m}_ACE2_Myotis_lucifugus_XP_023609437_hits_nt.fasta \
  --dp-thresholds 1,3,7 \
  --threads 32 \
  --outdir .
  
  done



