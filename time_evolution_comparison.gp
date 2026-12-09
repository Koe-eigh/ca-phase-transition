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
mu2_max = GPVAL_DATA_Y_MAX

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
set key outside right top
set logscale xy 10

# Both moments are zero at k = 0, so each linear maximum tells us
# whether there is a positive value at a positive time step.
array moment_columns[2] = [7, 9]
array moment_maxima[2] = [mu2_max, GPVAL_DATA_Y_MAX]
array moment_files[2] = ['time_evolution_mu2_loglog.png', 'time_evolution_variance_loglog.png']
array moment_titles[2] = ['Mean squared center position', 'Mean spatial variance']
array moment_labels[2] = ['<mu^2(k)>', '<sigma^2(k)>']
array empty_labels[2] = ['No positive squared center position values', 'No positive variance values']

do for [moment=1:2] {
    set output moment_files[moment]
    set title sprintf('%s (log-log axes)', moment_titles[moment])
    set ylabel moment_labels[moment]
    unset arrow
    unset label

    if (moment_maxima[moment] > 0) {
        set xrange [*:*]
        set yrange [*:*]
        if (grid_size > 0) {
            set arrow from first wrap_step, graph 0 to first wrap_step, graph 1 nohead dt 2 lc rgb '#666666'
            set label 'Periodic boundary' at first wrap_step, graph 0.96 right offset -0.5,0 tc rgb '#666666'
        }
        plot for [i=1:pair_count] datafile \
            using (selected($1,$2,i) ? $3 : 1/0):($3 > 0 && column(moment_columns[moment]) > 0 ? column(moment_columns[moment]) : 1/0) \
            with linespoints pt 7 ps 0.3 lw 2 lc rgb colors[i] \
            title sprintf('p = %.2f, q = %.2f', p_targets[i], q_targets[i]), \
            (moment == 2 ? x : 1/0) with lines lw 2 dt 2 lc rgb '#333333' title (moment == 2 ? 'y = k' : '')
    } else {
        set xrange [1:10]
        set yrange [1:10]
        set label empty_labels[moment] at graph 0.5, graph 0.5 center
        plot NaN notitle
    }
    unset output
}
