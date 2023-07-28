UNAME = $(shell uname)

LIST = sort.c error.c log.c
SRC_LIST = $(addprefix ../, $(LIST))
SRC_SCHEDULER = ../schedule.c $(addprefix ../, $(LIST))
EVENTS = events_scheduler.c schedule.c sort.c error.c log.c
SRC_EVENTS = $(addprefix ../, $(EVENTS))

test_slist: test_slist.c
	gcc -Wno-implicit-function-declaration -Wno-implicit-int -Wno-int-conversion -lm -gdwarf-2 -g3 -DUNITY_INCLUDE_DOUBLE -DUNITY_DOUBLE_PRECISION=1e-12f test_slist.c slist.c unity.c -o run_test_slist

test_list: test_list.c $(SRC_LIST)
	gcc -Wno-implicit-function-declaration -Wno-implicit-int -Wno-int-conversion -lm -gdwarf-2 -g3 test_list.c unity.c $(SRC_LIST) -o run_test_list

test_scheduler: test_scheduler.c $(SRC_SCHEDULER)
	gcc -Wimplicit-function-declaration -Wimplicit-int -Wno-int-conversion -lm -gdwarf-2 -g3 -DUNITY_INCLUDE_DOUBLE -DUNITY_DOUBLE_PRECISION=1e-12f test_scheduler.c unity.c $(SRC_SCHEDULER) -lm -o run_test_scheduler

test_events: test_scheduler.c $(SRC_EVENTS)
	gcc -Wimplicit-function-declaration -Wimplicit-int -Wno-int-conversion -lm -gdwarf-2 -g3 -DUNITY_INCLUDE_DOUBLE -DUNITY_DOUBLE_PRECISION=1e-12f test_events.c unity.c $(SRC_EVENTS) -lm -o run_test_events

test_rng: test_rng.c ../rng.c ../rng.h
	gcc -Wimplicit-function-declaration -Wimplicit-int -Wno-int-conversion -lm -gdwarf-2 -g3 -DUNITY_INCLUDE_DOUBLE -DUNITY_DOUBLE_PRECISION=1e-12f test_rng.c ../rng.c rand.c unity.c -o run_test_rng

test_dist: test_dist.c ../dist.c ../rng.c ../rng.h
	gcc -Wimplicit-function-declaration -Wimplicit-int -Wno-int-conversion -lm -gdwarf-2 -g3 -DUNITY_INCLUDE_DOUBLE -DUNITY_DOUBLE_PRECISION=1e-12f test_dist.c ../dist.c ../rng.c ../log.c rand.c unity.c -o run_test_dist

test_logger: test_logger.c ../log.c
	gcc -Wno-implicit-function-declaration -Wno-implicit-int -Wno-int-conversion -lm -gdwarf-2 -g3 -DUNITY_INCLUDE_DOUBLE -DUNITY_DOUBLE_PRECISION=1e-12f test_logger.c ../log.c unity.c -o run_test_logger

test_params: test_params.c ../params.c
	gcc -Wimplicit-function-declaration -Wimplicit-int -Wno-int-conversion -lm -gdwarf-2 -g3 ../params.c test_params.c unity.c -o run_test_params	

test_parameters: test_parameters.c ../parameters.c
	gcc -Wimplicit-function-declaration -Wimplicit-int -Wno-int-conversion -lm -gdwarf-2 -g3 ../parameters.c ../log.c test_parameters.c unity.c -o run_test_parameters	

test_array: test_array.c ../array.c
	gcc -Wimplicit-function-declaration -Wimplicit-int -Wno-int-conversion -lm -gdwarf-2 -g3 -DUNITY_INCLUDE_DOUBLE -DUNITY_DOUBLE_PRECISION=1e-12f ../array.c ../log.c test_array.c unity.c -o run_test_array

test_data: test_data.c
	gcc -Wimplicit-function-declaration -Wimplicit-int -Wno-int-conversion -lm -gdwarf-2 -g3 -DUNITY_INCLUDE_DOUBLE -DUNITY_DOUBLE_PRECISION=1e-12f  ../log.c ../array.c ../data.c test_data.c unity.c -o run_test_data

test_misc: test_misc.c
	gcc -Wimplicit-function-declaration -Wimplicit-int -Wno-int-conversion -lm -gdwarf-2 -g3 -DUNITY_INCLUDE_DOUBLE -DUNITY_DOUBLE_PRECISION=1e-12f  ../log.c test_misc.c unity.c -o run_test_misc

test_sim: test_sim.c
	gcc -Wimplicit-function-declaration -Wimplicit-int -Wno-int-conversion -lm -gdwarf-2 -g3 -DUNITY_INCLUDE_DOUBLE -DUNITY_DOUBLE_PRECISION=1e-12f  ../log.c  ../simulated_individuals.c test_sim.c unity.c -o run_test_sim

clean:
	rm -rf *.dSYM
	rm -f run_*

A = a.c b.c
dir = production
SOURCES = $(addprefix xx/, $(A))

print:
	echo $(SRC_LIST)
	echo $(UNAME)

