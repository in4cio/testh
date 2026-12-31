# Shortcuts for the CMake commands in the README and for the user manual.
BUILD ?= build

all:
	cmake -S . -B $(BUILD) -DCMAKE_BUILD_TYPE=Release
	cmake --build $(BUILD)

check: all
	ctest --test-dir $(BUILD) --output-on-failure

# needs LaTeX with latexmk
manual:
	cd userManual && latexmk -pdf userManual.tex
	cp userManual/userManual.pdf userManual.pdf

clean:
	rm -rf $(BUILD)
	cd userManual && rm -f userManual.aux userManual.bbl userManual.blg \
		userManual.fdb_latexmk userManual.fls userManual.log userManual.out \
		userManual.pdf userManual.toc

.PHONY: all check manual clean
