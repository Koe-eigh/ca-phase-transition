FPM ?= fpm
GNUPLOT ?= gnuplot
PYTHON ?= python3

p_steps ?= 21
q_steps ?= 21
max_steps ?= 200
grid_size ?= 200
simulation_count ?= 10
cut_p_below_half ?= false
seed ?=
output_dir ?= experiments/latest

plot_scripts := phase_diagram.gp phase_diagram_3d.gp phase_diagram_contours.gp \
                phase_diagram_loglog.gp phase_boundary_fit.gp \
                time_evolution.gp time_evolution_comparison.gp
ifeq ($(shell test "$(max_steps)" -ge 50 2>/dev/null && echo yes),yes)
plot_scripts += mean_mu_heatmap.gp
endif

.PHONY: experiment
experiment:
	@set -eu; \
	case "$(cut_p_below_half)" in \
	  true|false) ;; \
	  *) echo 'cut_p_below_half must be true or false' >&2; exit 2 ;; \
	esac; \
	set -- "$(p_steps)" "$(q_steps)" "$(max_steps)" "$(grid_size)" "$(simulation_count)"; \
	if [ -n "$(seed)" ]; then set -- "$$@" --seed "$(seed)"; fi; \
	if [ "$(cut_p_below_half)" = true ]; then set -- "$$@" --cut-p-below-half; fi; \
	mkdir -p "$(output_dir)"; \
	rm -f "$(abspath $(output_dir))/plot-timing.txt"; \
	OUTPUT_DIR="$(abspath $(output_dir))" $(FPM) run --profile release \
	  --runner ./scripts/run-in-output-dir.sh -- "$$@"; \
	cd "$(abspath $(output_dir))"; \
	{ for script in $(plot_scripts); do \
	    if [ "$$script" = mean_mu_heatmap.gp ]; then \
	      $(PYTHON) "$(CURDIR)/scripts/prepare-mean-mu.py"; \
	    fi; \
	    printf '%s\n' "$$script" >&2; \
	    time -p sh -c 'exec "$$@" 2>&3' sh $(GNUPLOT) "$(CURDIR)/$$script"; \
	  done; } 3>&2 2> plot-timing.txt.tmp; \
	mv plot-timing.txt.tmp plot-timing.txt; \
	echo "Experiment complete: $(abspath $(output_dir))"
