set -u

CLIN="${CLIN:-/home/grupo4/data/brca_tcga_pan_can_atlas_2018/data_clinical_patient.txt}"
MUT="${MUT:-/home/grupo4/data/brca_tcga_pan_can_atlas_2018/data_mutations.txt}"
MAFDIR="${MAFDIR:-/home/grupo4/dataset/mutacoes_somaticas1}"
FASTQC_DIR="${FASTQC_DIR:-/home/grupo4/dataset/fastqc_reports}"
FLAGSTAT_DIR="${FLAGSTAT_DIR:-/home/grupo4/dataset/mapeamento_hg38}"
IDS="${IDS:-SRR8619113 SRR8619133 SRR8619154 SRR8619186}"
OUT="${OUT:-resultados_analise_final}"

DRV='^(PIK3CA|TP53|CDH1|GATA3|MAP3K1|PTEN|KMT2C|AKT1|ERBB2|RB1|NF1|NCOR1|ARID1A|CBFB|MAP2K4|ESR1|FOXA1|BRCA1|BRCA2|ATM|CHEK2|KRAS|BRAF|HRAS)$'

mkdir -p "$OUT"
for f in "$CLIN" "$MUT"; do [ -f "$f" ] || { echo "Arquivo nao encontrado: $f"; exit 1; }; done
for id in $IDS; do [ -f "$MAFDIR/$id.funcotated.maf" ] || { echo "MAF nao encontrado: $MAFDIR/$id.funcotated.maf"; exit 1; }; done

echo ">>> [1/4] QC (FastQC) e alinhamento (flagstat)"
{
for id in $IDS; do
  for r in 1 2; do
    z="$FASTQC_DIR/${id}_${r}_fastqc.zip"
    if [ -f "$z" ]; then
      echo "== ${id}_${r}"
      unzip -p "$z" "*/fastqc_data.txt" | grep -E "^(Total Sequences|Sequence length|%GC)"
      unzip -p "$z" "*/summary.txt" | grep -E "FAIL|WARN" || echo "todos os modulos PASS"
    fi
  done
  f="$FLAGSTAT_DIR/${id}_flagstat.txt"
  if [ -f "$f" ]; then echo "== flagstat $id"; head -n 9 "$f"; fi
done
} > "$OUT/qc_alinhamento.txt" 2>&1

echo ">>> [2/4] TCGA-BRCA: prevalencia por subtipo"
awk -F'\t' '
FNR==NR {
  if ($0 ~ /^#/) next
  if (!h1) { for(i=1;i<=NF;i++) a[$i]=i; h1=1
             if (!("SUBTYPE" in a)) { print "ERRO: sem coluna SUBTYPE" > "/dev/stderr"; exit 1 }
             next }
  st[$a["PATIENT_ID"]] = $a["SUBTYPE"]; next
}
$0 ~ /^#/ { next }
!h2 { for(i=1;i<=NF;i++) b[$i]=i; h2=1; next }
{
  p = substr($b["Tumor_Sample_Barcode"],1,12)
  if (!(p in st) || st[p]=="") next
  if (!(p in seq)) { seq[p]=1; n[st[p]]++ }
  vc=$b["Variant_Classification"]
  if (vc!="Missense_Mutation" && vc!="Nonsense_Mutation" && vc!="Frame_Shift_Del" && vc!="Frame_Shift_Ins") next
  g=$b["Hugo_Symbol"]; s=st[p]; k=g SUBSEP p
  if (!(k in seen)) { seen[k]=1; cnt[g,s]++; tot[g]++ }
}
END {
  m=0; for (s in n) subs[++m]=s
  printf "Gene\tTotal_pacientes"; for(j=1;j<=m;j++) printf "\t%s(n=%d)", subs[j], n[subs[j]]; print ""
  for (g in tot) { printf "%s\t%d", g, tot[g]; for(j=1;j<=m;j++) printf "\t%.1f", 100*cnt[g,subs[j]]/n[subs[j]]; print "" }
}' "$CLIN" "$MUT" > "$OUT/tcga_prevalencia_completa.tsv"

{ head -n 1 "$OUT/tcga_prevalencia_completa.tsv"
  tail -n +2 "$OUT/tcga_prevalencia_completa.tsv" | sort -t$'\t' -k2,2nr -k1,1 | head -n 20
} > "$OUT/tcga_top20.tsv"
tail -n +2 "$OUT/tcga_top20.tsv" | cut -f1 > "$OUT/genes_chave.txt"

echo ">>> [3/4] Linhagens: funil de filtros, drivers e genes frequentes"
printf "amostra\ttotais_MAF\tfuncionais\tfuncionais_VAF<0.05\tDP20_alt5_VAF5\tsem_dbSNP_comum\tsem_dbSNP_exclusivo\treducao_pct\n" > "$OUT/funil_filtros.tsv"
printf "amostra\tgene\tclasse\tproteina\tVAF\tprofundidade\tdbSNP_comum\tdbSNP/COSMIC\tresultado\n" > "$OUT/drivers_linhagens.tsv"
: > "$OUT/top20_linhagens_long.tsv"

for id in $IDS; do
  awk -F'\t' -v id="$id" -v drv="$DRV" -v ff="$OUT/funil_filtros.tsv" -v df="$OUT/drivers_linhagens.tsv" -v tf="$OUT/top20_linhagens_long.tsv" '
  function nz(x){ return (x!="" && x!="." && x!="0" && x!="false" && x!="NA") }
  FNR==NR { gk[$1]=1; next }
  $0 ~ /^#/ { next }
  !h { for(i=1;i<=NF;i++) c[$i]=i; h=1; next }
  {
    tot++
    vc=$c["Variant_Classification"]
    if (!(vc=="Missense_Mutation"||vc=="Nonsense_Mutation"||vc=="Frame_Shift_Del"||vc=="Frame_Shift_Ins")) next
    f1++
    alt=$c["t_alt_count"]+0; ref=$c["t_ref_count"]+0; dp=alt+ref; vaf=$c["tumor_f"]+0
    if (vaf<0.05) low++
    if (dp<20 || alt<5 || vaf<0.05) next
    f2++
    common=(nz($c["dbSNP_COMMON"]) || nz($c["dbSNP_G5"]))
    rs=nz($c["dbSNP_RS"]); cosm=nz($c["COSMIC_overlapping_mutations"])
    if (!common) f3++
    ok=((!common) && !(rs && !cosm))
    if (ok) f4++
    g=$c["Hugo_Symbol"]
    if (ok && (g in gk)) top[g]++
    if (g ~ drv) {
      src=(rs?"dbSNP":"-") "/" (cosm?"COSMIC":"-")
      printf "%s\t%s\t%s\t%s\t%.2f\t%d\t%s\t%s\t%s\n", id,g,vc,$c["Protein_Change"],vaf,dp,(common?"comum":"-"),src,(ok?"TIER1":"descartada") >> df
    }
  }
  END {
    printf "%s\t%d\t%d\t%d\t%d\t%d\t%d\t%.1f\n", id,tot,f1,low,f2,f3,f4,(f1>0?(1-f4/f1)*100:0) >> ff
    for (g in gk) print g "\t" id "\t" top[g]+0 >> tf
  }' "$OUT/genes_chave.txt" "$MAFDIR/$id.funcotated.maf"
done

{ head -n 1 "$OUT/drivers_linhagens.tsv"
  tail -n +2 "$OUT/drivers_linhagens.tsv" | sort -t$'\t' -k2,2 -k1,1
} > "$OUT/drivers_linhagens_ordenado.tsv"

echo ">>> [4/4] Tabela dos 20 genes mais frequentes x linhagens"
awk -F'\t' -v ids="$IDS" '
FNR==NR { if (FNR>1) { go[++ng]=$1; tc[$1]=$2 } ; next }
{ v[$1,$2]=$3 }
END {
  ni=split(ids, I, " ")
  printf "Gene\tPacientes_TCGA"; for(j=1;j<=ni;j++) printf "\t%s", I[j]; print ""
  for(k=1;k<=ng;k++){ g=go[k]; printf "%s\t%d", g, tc[g]
    for(j=1;j<=ni;j++){ printf "\t%d", v[g,I[j]]+0; s[j]+=v[g,I[j]] } print "" }
  printf "Total\t"; for(j=1;j<=ni;j++) printf "\t%d", s[j]; print ""
}' "$OUT/tcga_top20.tsv" "$OUT/top20_linhagens_long.tsv" > "$OUT/tabela5_top20_linhagens.tsv"

echo; echo "===== TCGA: top 20 (% de pacientes por subtipo) ====="; column -t -s$'\t' "$OUT/tcga_top20.tsv"
echo; echo "===== Funil de filtros por linhagem ====="; column -t -s$'\t' "$OUT/funil_filtros.tsv"
echo; echo "===== Genes drivers (24 genes) ====="; column -t -s$'\t' "$OUT/drivers_linhagens_ordenado.tsv"
echo; echo "===== 20 genes mais frequentes do TCGA nas linhagens ====="; column -t -s$'\t' "$OUT/tabela5_top20_linhagens.tsv"
echo; echo "Arquivos gerados em: $(cd "$OUT" && pwd)"
