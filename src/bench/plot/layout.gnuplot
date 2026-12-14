methods = "gf krr_dp krr_series sw"
set datafile separator comma
stats data using "n" nooutput
n_min = int(STATS_min)
n_max = int(STATS_max)
stats data using "k" nooutput
k_min = int(STATS_min)
k_max = int(STATS_max)

# bottom and top are in bp, so the panels of both figures have the same size.
height = 100
set terminal cairolatex pdf colortext size 14.6cm,(height/72.0)in font ',8'
set output output
set style fill solid 1.0 noborder
set border lw 0.5
set xrange [n_min-0.5:n_max+0.5]
set yrange [k_min-0.5:k_max+0.5]
set xtics () nomirror scale 0.5 out
set ytics () nomirror scale 0.5 out
set cbtics autofreq scale 0.5 out
unset key
unset mcbtics
set xtics add (n_min, n_max)
if (n_min < n_max/2 && n_max/2 < n_max) { set xtics add (n_max/2) }
set ytics add (k_min, k_max)
if (k_min < k_max/2 && k_max/2 < k_max) { set ytics add (k_max/2) }
stats [*:*][*:*] data using (column(metric)*scale) nooutput
low = floor(log(STATS_min)/log(base))
high = ceil(log(STATS_max)/log(base))
if (high < low+2) { high = low+2 }
set cbrange [base**low:base**high]
set palette maxcolors high-low
set multiplot layout 1,4 margins 0.07,0.86,bottom/height,top/height \
  spacing 0.035,0

do for [col=1:4] {
  set table $panel separator comma
  plot data using (column("n")):(column("k")): \
    (sprintf("%.17g",column(metric)*scale)) \
    with table if (strcol("method") eq word(methods,col))
  unset table
  if (col == 4) {
    set colorbox user origin 0.89,bottom/height size 0.018,(top-bottom)/height
  } else { unset colorbox }
  set title titles[col]
  set ylabel (col == 1 ? "$k$" : "")
  set format y (col == 1 ? "%g" : "")
  if (n_min < n_max && k_min < k_max) {
    plot $panel using 1:2:3 with image
  } else {
    plot $panel using 1:2:(0.5):(0.5):3 with boxxyerror fillcolor palette
  }
}
unset multiplot
