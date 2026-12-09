# Run from the experiment directory. Pass p_fixed or q_fixed with -e.
reset
if (exists('p_fixed') && exists('q_fixed')) {
    exit error 'Set only one of p_fixed and q_fixed'
}
if (!exists('p_fixed') && !exists('q_fixed')) q_fixed = 0.5

fixed_column = exists('p_fixed') ? 1 : 2
fixed_value = exists('p_fixed') ? p_fixed : q_fixed
fixed_name = fixed_column == 1 ? 'p' : 'q'
varied_name = fixed_column == 1 ? 'q' : 'p'

# Interpolate the fitted contour at the fixed coordinate.
if (!exists('boundary_value')) {
    boundary_filter = \
        'NF >= 2 && !/^#/ {x = $col; y = $(3-col); ' . \
        'if (x == value) {printf "%.17g", y; exit} ' . \
        'if (seen && (prev_x-value)*(x-value) < 0) ' . \
        '{printf "%.17g", prev_y + (y-prev_y)*(value-prev_x)/(x-prev_x); exit} ' . \
        'prev_x=x; prev_y=y; seen=1}'
    crossing = system(sprintf("LC_ALL=C awk -v col=%d -v value=%.17g '%s' fitted_boundary.dat", fixed_column, fixed_value, boundary_filter))
    if (words(crossing) == 0) {
        exit error 'No fitted boundary crossing at the fixed probability. Set boundary_value to override.'
    }
    boundary_value = real(crossing)
}

# Keep the two closest samples per side and add samples approximately
# 0.05 and 0.15 away on each side. Deduplicate on coarse grids.
target_filter = \
    'function abs(x) {return x < 0 ? -x : x} ' . \
    'NF >= 4 && !/^#/ && ($col-value)^2 < 1e-18 {v = $(3-col); values[++n] = v; d = v-boundary; ' . \
    'if (abs(d) <= 1e-9) {hit=n; next} ' . \
    'side = d < 0 ? 0 : 4; ' . \
    'for (j=1; j<=4; j++) {slot=side+j; target=j<=2 ? 0 : (j==3 ? 0.05 : 0.15); ' . \
    'distance=abs(abs(d)-target); ' . \
    'if (j==2 && best[side+1]==n) continue; ' . \
    'if (!best[slot] || distance<error[slot]) { ' . \
    'if (j==1 && best[slot]) {best[slot+1]=best[slot]; error[slot+1]=error[slot]} ' . \
    'best[slot]=n; error[slot]=distance}}} ' . \
    'END {for (j=1; j<=8; j++) keep[best[j]]=1; keep[hit]=1; ' . \
    'for (i=1; i<=n; i++) if (keep[i]) printf "%s ", values[i]}'
targets = system(sprintf("LC_ALL=C awk -v col=%d -v value=%.17g -v boundary=%.17g '%s' phase_diagram.dat", fixed_column, fixed_value, boundary_value, target_filter))
target_count = words(targets)
if (target_count == 0) {
    exit error 'No sampled points at the fixed probability in phase_diagram.dat'
}

# Read the large time series once, keeping only the selected traces.
slice_filter = \
    'BEGIN {count=split(targets, values)} ' . \
    '/^#/ {next} /^[[:space:]]*$/ {checked=0; next} ' . \
    '!checked {series=0; checked=1; if (($col-value)^2 < 1e-18) ' . \
    'for (i=1; i<=count; i++) if (($(3-col)-values[i])^2 < 1e-18) series=i} ' . \
    'series {print $3, series, $9}'
slice = sprintf("< LC_ALL=C awk -v col=%d -v value=%.17g -v targets='%s' '%s' time_evolution.dat", fixed_column, fixed_value, targets, slice_filter)
set table $variance
plot slice using 1:2:3 with table
unset table

set terminal pngcairo size 1200,720
set output sprintf('time_evolution_variance_%s_fixed_%.10g.png', fixed_name, fixed_value)
set title sprintf("Mean spatial variance at fixed %s = %.10g\nFitted boundary at %s = %.4g", fixed_name, fixed_value, varied_name, boundary_value)
set xlabel 'time step k'
set ylabel '<sigma^2(k)>'
set xrange [0:*]
set autoscale xfixmax
set offsets 0, graph 0.04, 0, 0
set yrange [0:*]
set grid
set key outside right top

if (!exists('grid_size')) {
    grid_size = int(real('0'.system("awk '/^grid_size:/ {print $2; exit}' summary.txt 2>/dev/null")))
}
if (grid_size > 0) {
    wrap_step = ceil(grid_size / 2.0)
    set arrow from first wrap_step, graph 0 to first wrap_step, graph 1 nohead front dt 3 lc rgb '#555555'
    set label 'Periodic boundary' at first wrap_step, graph 0.96 right offset -0.5,0 front tc rgb '#555555'
}
dash_type(i) = real(word(targets,i)) < boundary_value - 1e-9 ? 2 : 1
plot for [i=1:target_count] $variance \
    using ($2 == i && valid(3) ? $1 : 1/0):3 with lines lw 2 dt dash_type(i) \
    title sprintf('%s = %.10g', varied_name, real(word(targets,i)))
unset output

# Estimate the log-log slope over the usable pre-wrap window.
has_positive_variance = GPVAL_DATA_Y_MAX > 0
last_step = GPVAL_DATA_X_MAX
if (!exists('fit_k_min')) fit_k_min = 10
fit_end = grid_size > 0 && last_step >= wrap_step ? wrap_step - 1 : last_step
if (exists('fit_k_max') && fit_k_max < fit_end) fit_end = fit_k_max
if (fit_k_min <= 0) exit error 'fit_k_min must be positive'
set xrange [*:*]
set yrange [*:*]
array exponents[target_count]
do for [i=1:target_count] {
    exponents[i] = 'n/a'
    if (has_positive_variance && fit_end > fit_k_min) {
        undefine REG_*
        stats $variance using ($2 == i && $1 >= fit_k_min && $1 <= fit_end && valid(3) && $3 > 0 ? log($1) : 1/0):($3 > 0 ? log($3) : 1/0) name 'REG' nooutput
        if (exists('REG_slope') && REG_records >= 2 && REG_min_x < REG_max_x) {
            exponents[i] = sprintf('%.2f', REG_slope)
        }
    }
}

set output sprintf('time_evolution_variance_%s_fixed_%.10g_loglog.png', fixed_name, fixed_value)
set title sprintf("Mean spatial variance at fixed %s = %.10g (log-log)\nFitted boundary at %s = %.4g | slope fit over k = %g to %g", fixed_name, fixed_value, varied_name, boundary_value, fit_k_min, fit_end)
set logscale xy 10
if (has_positive_variance) {
    plot for [i=1:target_count] $variance \
        using ($2 == i && $1 > 0 && valid(3) && $3 > 0 ? $1 : 1/0):3 \
        with lines lw 2 dt dash_type(i) title sprintf('%s = %.10g  (α = %s)', varied_name, real(word(targets,i)), exponents[i]), \
        x with lines lw 2 dt 2 lc rgb '#333333' title 'y = k'
} else {
    set xrange [1:10]
    set yrange [1:10]
    unset arrow
    unset label
    set label 'No positive variance values' at graph 0.5, graph 0.5 center
    plot NaN notitle
}
unset output
