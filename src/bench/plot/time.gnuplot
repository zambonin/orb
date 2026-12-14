metric = "median_ns"
scale = 1e-9
base = 10
set logscale cb 10
set palette defined (0 "#cde2fb", 1 "#9ec5f4", 2 "#6da7ec", 3 "#3987e5", \
                     4 "#256abf", 5 "#184f95", 6 "#0d366b")
set format cb "$10^{%T}$"
set cblabel "Median time (s)" offset 2,0

array titles[4] = ['$\mathrm{unrank}_{\mathcal{L}_{n,k}}$', "KRR (dynamic)", \
                   "KRR (series)", "SW"]
set title offset 0,0.2
set format x ""
bottom = 5.86
top = 77.05
