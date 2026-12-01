# Compare several (p, q) pairs from time_evolution.dat in one figure.
# Edit these arrays together to change the selected parameter pairs.
reset
array p_targets[4] = [0.75, 0.80, 0.75, 0.85]
array q_targets[4] = [0.50, 0.50, 0.75, 0.50]
array colors[4] = ['#d1495b', '#16324f', '#198c72', '#b08325']
pair_count = 4
datafile = 'time_evolution.dat'
tolerance = 1e-9
selected(p, q, i) = abs(p - p_targets[i]) < tolerance && abs(q - q_targets[i]) < tolerance

set terminal pngcairo size 1200,1000
set output 'time_evolution_comparison.png'
set multiplot layout 2,1 title 'DKCA spatial moments by (p, q)'
set grid
set xrange [0:*]
set yrange [0:*]

# Read the ring size from the experiment summary unless supplied with -e.
if (!exists('grid_size')) {
    grid_size = int(real('0'.system("awk '/^grid_size:/ {print $2; exit}' summary.txt 2>/dev/null")))
}
if (grid_size > 0) {
    wrap_step = ceil(grid_size / 2.0)
    set arrow from first wrap_step, graph 0 to first wrap_step, graph 1 nohead dt 2 lc rgb '#666666'
    set label 'Periodic boundary' at first wrap_step, graph 0.96 right offset -0.5,0 tc rgb '#666666'
}
set lmargin 11
set rmargin 22
set key outside right top

# Column 7: <mu^2(k)>; column 9: <sigma^2(k)>.
# NaN values after extinction are skipped automatically.
set title 'Mean squared center position'
set ylabel '<mu^2(k)>'
plot for [i=1:pair_count] datafile \
    using (selected($1,$2,i) ? $3 : 1/0):(selected($1,$2,i) ? $7 : 1/0) \
    with lines lw 2 lc rgb colors[i] title sprintf('p = %.2f, q = %.2f', p_targets[i], q_targets[i])

unset key
set title 'Mean spatial variance'
set xlabel 'time step k'
set ylabel '<sigma^2(k)>'
plot for [i=1:pair_count] datafile \
    using (selected($1,$2,i) ? $3 : 1/0):(selected($1,$2,i) ? $9 : 1/0) \
    with lines lw 2 lc rgb colors[i] notitle

unset multiplot
unset output

set terminal pngcairo size 1200,600
set output 'time_evolution_variance_loglog.png'
set title 'Mean spatial variance (log-log axes)'
set key outside right top
set logscale xy 10
set xrange [*:*]
set yrange [*:*]

# The preceding linear plot includes zeros, so its data maximum tells us
# whether there is any positive variance to show on the log axes.
if (GPVAL_DATA_Y_MAX > 0) {
    plot for [i=1:pair_count] datafile \
        using (selected($1,$2,i) ? $3 : 1/0):($3 > 0 && $9 > 0 ? $9 : 1/0) \
        with linespoints pt 7 ps 0.3 lw 2 lc rgb colors[i] \
        title sprintf('p = %.2f, q = %.2f', p_targets[i], q_targets[i])
} else {
    set xrange [1:10]
    set yrange [1:10]
    unset arrow
    unset label
    set label 'No positive variance values' at graph 0.5, graph 0.5 center
    plot NaN notitle
}
unset output
