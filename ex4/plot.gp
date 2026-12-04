set terminal pdfcairo size 10cm,6.5cm font "Latin Modern Math,8"
set output "grafico.pdf"

set xlabel "{/Latin-Modern-Math:Italic t} [Milhões de anos]"
set ylabel "Energia [J]"

set xrange [0:451]

set grid lw 1 lc rgb "#767676" dt 3

plot "Energia.dat" every 3::0 u 1:3 w l lc rgb "#2553b8" title "{/Latin-Modern-Math:Italic V}", \
     "Energia.dat" every 3::1 u 1:3 w l lc rgb "#ff3030" title "{/Latin-Modern-Math:Italic T}", \
     "Energia.dat" every 3::2 u 1:3 w l lc rgb "#175e0c" title "{/Latin-Modern-Math:Italic E}"
