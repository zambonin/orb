metric = "median_ns"
scale = 1e-9
base = 10
set logscale cb 10
set palette defined (0 "#cde2fb", 1 "#9ec5f4", 2 "#6da7ec", 3 "#3987e5", \
                     4 "#256abf", 5 "#184f95", 6 "#0d366b")
set format cb "$10^{%T}$"
set cblabel "Median time (s)" offset 2,0
