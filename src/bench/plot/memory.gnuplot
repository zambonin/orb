metric = "peak_bytes"
scale = 1.0/1024
base = sqrt(2)
set logscale cb 2
set palette defined (0 "#fde3d4", 1 "#f8bfa0", 2 "#f39a6d", 3 "#eb6834", \
                     4 "#c64e1f", 5 "#983812", 6 "#6b250a")
set format cb "%g"
set cblabel "Peak heap (KiB)" offset 2,0

array titles[4] = ["", "", "", ""]
set format x "%g"
set xlabel "$n$" offset 0,0.23
bottom = 24.86
top = 96.05
