PACKAGE         := mcmlpy

COVERAGE_MIN    := 100
# this notebook needs the C program mc_lost
LITE_SKIP_NOTEBOOKS := lost-light.ipynb

include common.mk

## mco            - Rerun mcml_v1 and mcml to replace the sample files (local only)
.PHONY: mco
mco:
	cd docs/data && for f in mc-lost-v1-*.mci angles-v1.mci; do mcml_v1 $$f </dev/null || exit 1; done
	cd docs/data && for f in mc-lost-v2-*.mci angles-v2-*.mci; do mcml $$f </dev/null || exit 1; done
