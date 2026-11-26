# Reproduce every finite computation of the manuscript.
#   make data   -- build the C generator and the overpartition residue tables (~20 s on 2 cores)
#   make check  -- run all verification scripts, logs written to logs/
CC ?= gcc
CFLAGS ?= -O3

TABLES = data/pbar_mod5.bin data/pbar_mod7.bin data/pbar_mod11.bin data/pbar_mod13.bin \
         data/pbar_mod17.bin data/pbar_mod19.bin data/pbar_mod23.bin

all: check

src/overpartition_mod: src/overpartition_mod.c
	$(CC) $(CFLAGS) -o $@ $<

data/pbar_mod5.bin:  src/overpartition_mod ; mkdir -p data && src/overpartition_mod 2000000 5 $@
data/pbar_mod7.bin:  src/overpartition_mod ; mkdir -p data && src/overpartition_mod 3940000 7 $@
data/pbar_mod11.bin: src/overpartition_mod ; mkdir -p data && src/overpartition_mod 200000 11 $@
data/pbar_mod13.bin: src/overpartition_mod ; mkdir -p data && src/overpartition_mod 3400000 13 $@
data/pbar_mod17.bin: src/overpartition_mod ; mkdir -p data && src/overpartition_mod 5600000 17 $@
data/pbar_mod19.bin: src/overpartition_mod ; mkdir -p data && src/overpartition_mod 7400000 19 $@
data/pbar_mod23.bin: src/overpartition_mod ; mkdir -p data && src/overpartition_mod 4000000 23 $@

data: $(TABLES)

check: data
	python3 run_all.py

clean:
	rm -f src/overpartition_mod data/*.bin

.PHONY: all data check clean
