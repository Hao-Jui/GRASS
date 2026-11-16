# DISPOSABLE transcription tool (not a deliverable): rows of the paper's Table I or II from `pdftotext` output,
# run once per mode: pdftotext -layout paper.pdf layout.txt; pdftotext paper.pdf raw.txt;
# LC_ALL=C awk -v tab=I -f disposable_parse_tables.awk layout.txt > layout_TI.tsv  (and tab=II, raw.txt); diff the TSVs.
function flush(   i, n, v, e, mp, ep) {
  if (name == "") return
  n = nt
  if (tab == "I") {
    if (n != 14) { printf("ROWERR %s tokens=%d\n", name, n) > "/dev/stderr"; bad++ }
    tp = T[11]; te = T[13]
    ep = (tp == "10") ? stray : substr(tp, 3)
    if (tp == "10" && stray == "") { printf("ROWERR %s lone 10 without stray exponent\n", name) > "/dev/stderr"; bad++ }
    ee = (te == "10") ? stray : substr(te, 3)
    printf("%s", name)
    for (i = 1; i <= 9; i++) printf("\t%s", T[i])
    printf("\t%se%s\t%se%s\t%s", T[10], ep, T[12], ee, T[14])
    printf("\n")
    if (tp == "10") stray = ""
  } else {
    if (n != 10) { printf("ROWERR %s tokens=%d\n", name, n) > "/dev/stderr"; bad++ }
    printf("%s", name)
    for (i = 1; i <= 10; i++) printf("\t%s", T[i])
    printf("\n")
  }
  rows++
  name = ""; nt = 0
}
BEGIN { inreg = 0; name = ""; nt = 0; stray = ""; rows = 0; bad = 0 }
{
  if (index($0, "TABLE " tab ":") > 0) { inreg = 1; next }
  if (!inreg) next
  if ($1 == "Average") { flush(); inreg = 0; next }
  for (k = 1; k <= NF; k++) {
    t = $k
    if (t == "EOS") continue
    if (t ~ /^[A-Z][A-Za-z0-9]*$/ && t != "EOS") { flush(); name = t; continue }
    if (t == "\303\227") continue      # multiplication sign
    if (t ~ /^-?[0-9]+\.[0-9]+$/) { T[++nt] = t; continue }
    if (t ~ /^10[0-9]*$/) { T[++nt] = t; continue }
    if (t ~ /^[0-9][0-9]$/) { stray = t; continue }
  }
}
END { flush(); printf("rows=%d bad=%d\n", rows, bad) > "/dev/stderr" }
