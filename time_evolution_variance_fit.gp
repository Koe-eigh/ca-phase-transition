# Run from an experiment directory containing time_evolution.dat.
# Set fit_k_min and fit_k_max with gnuplot -e to change the regression window.
reset
array p[4] = [0.75, 0.80, 0.75, 0.85]
array q[4] = [0.50, 0.50, 0.75, 0.50]
array colors[4] = ['#d1495b', '#16324f', '#198c72', '#b08325']
n = |p|

# Extract the comparison traces in one pass through the simulation output.
pairs = ''
do for [i=1:n] { pairs = pairs . sprintf(' %.9f,%.9f', p[i], q[i]) }
select_rows = 'BEGIN {n=split(pairs,a," "); for(i=1;i<=n;i++) id[a[i]]=i} ' . \
    'NF>=9 && $1!="#" && $3>0 {key=sprintf("%.9f,%.9f",$1,$2); if(key in id) print id[key],$3,$9}'
set table $traces
plot sprintf("< LC_ALL=C awk -v pairs='%s' '%s' time_evolution.dat", pairs, select_rows) using 1:2:3 with table
unset table
stats $traces using ($3>0 ? $2 : 1/0) nooutput
if (!exists('STATS_max')) exit error 'No positive variance for the selected pairs'
if (!exists('grid_size')) grid_size = real('0'.system("awk '/^grid_size:/ {print $2; exit}' summary.txt 2>/dev/null"))
if (!exists('fit_k_min')) fit_k_min = 10
if (!exists('fit_k_max')) fit_k_max = grid_size>0 ? (ceil(grid_size/2.0)-1 < STATS_max ? ceil(grid_size/2.0)-1 : STATS_max) : STATS_max
if (fit_k_min<=0 || fit_k_max<=fit_k_min) exit error 'Invalid fit window'

array slope[n]
array intercept[n]
array labels[n]
in_window(k) = k>=fit_k_min && k<=fit_k_max
print sprintf('Fit window: %g <= k <= %g', fit_k_min, fit_k_max)
do for [i=1:n] {
    undefine REG_*
    stats $traces using ($1==i && in_window($2) && $3>0 ? log($2) : 1/0):(log($3)) name 'REG' nooutput
    slope[i] = NaN
    intercept[i] = NaN
    labels[i] = sprintf('p=%.2f, q=%.2f', p[i], q[i])
    if (exists('REG_slope') && REG_records>=2 && REG_min_x<REG_max_x) {
        slope[i] = REG_slope
        intercept[i] = REG_intercept
        labels[i] = labels[i] . sprintf('  slope=%.5f', slope[i])
    } else {
        labels[i] = labels[i] . '  slope=n/a'
    }
    print labels[i]
}

set terminal pngcairo size 1200,650
set output 'time_evolution_variance_loglog_fit.png'
set logscale xy
set grid
set key outside right
set xlabel 'time step k'
set ylabel '<sigma^2(k)>'
set title sprintf('Mean spatial variance | dashed lines: log-log fits for %g <= k <= %g', fit_k_min, fit_k_max)
plot for [i=1:n] $traces using ($1==i && $3>0 ? $2 : 1/0):3 with points pt 7 ps 0.4 lc rgb colors[i] title labels[i], \
     for [i=1:n] $traces using ($1==i && in_window($2) && $3>0 ? $2 : 1/0):(exp(intercept[i]+slope[i]*log($2))) with lines dt 2 lw 2 lc rgb colors[i] notitle
unset output
