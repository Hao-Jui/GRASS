# awk -f summarize.awk sphere.log mpa1.log displacement.log dirac.log > timings.tsv
# Keep failures explicit. Errors can suppress a solve or projected pencil.
BEGIN {
  OFS="\t"
  print "case","omega_re","omega_im","set","layout_nodes","lu_info","inverse_calls", \
    "factor_min_s","factor_median_s","solve_min_s","solve_median_s","condition_min_s","condition_median_s"
}
FNR==1 {
  n=split(FILENAME, path,"/")
  name=path[n]
  sub(/\.log$/,"",name)
}
/^OMEGA / { re=$2; im=$3 }
/STATIC_DIRAC lambda/ { re=0; im=0 }
/^TIMES / {
  printf "%s\t%s\t%s\t%d\t%d\t%d\t%d",name,re,im,$3,($4==1?3:1),$5,$6
  for (stage=0;stage<3;stage++) {
    for (i=1;i<=5;i++) {
      x=$(7+stage+3*(i-1))+0
      j=i-1
      while (j>=1 && sample[j]>x) { sample[j+1]=sample[j]; j-- }
      sample[j+1]=x
    }
    if (sample[3]>0) printf "\t%.7g\t%.7g",sample[1],sample[3]
    else printf "\tNA\tNA"
  }
  print ""
}
