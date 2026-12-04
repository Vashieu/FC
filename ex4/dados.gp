set terminal pdfcairo size 10cm,6.5cm font "Latin Modern Math,8"
set output "dados.pdf"

set xlabel "{/Latin-Modern-Math:Italic t} [Myr]"
set ylabel "N(t)"

set grid lw 1 lc rgb "#767676" dt 3

plot "distribuicao_500.dat"  w l lc rgb "#2553b8" title "{/Latin-Modern-Math:Italic N : r < r_c}", \
