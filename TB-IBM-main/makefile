UTIL = log.c rng.c dist.c error.c array.c data.c
SCHEDULE = events.c events_scheduler.c schedule.c sort.c
COMMON = simulated_individuals.c  service.c parameters.c reports.c tb_dynamics.c test_treatment.c population.c
OTHER = JET_Funcs.c fileio.c model.c 
TEMP = temp.c legacy/fileio.c legacy/service.c parameters.c population.c model.c

# A debug version. 
all: main_model.c model.c $(COMMON) $(SCHEDULE) $(UTIL)
	gcc -std=c99 -Wno-unused-but-set-variable -Wno-unused-function -Wall -gdwarf-2 -g3  main_model.c model.c $(COMMON) $(SCHEDULE) $(UTIL) -lm -o run_ibm

# The standard version. 
#all: main_model.c model.c $(COMMON) $(SCHEDULE) $(UTIL)
#	gcc -std=c99 -O2 -Wimplicit-function-declaration -Wimplicit-int -gdwarf-2 -g3  main_model.c model.c $(COMMON) $(SCHEDULE) $(UTIL) -lm -o run_ibm
#
#debug: main_model.c model.c $(COMMON) $(SCHEDULE) $(UTIL)
#	gcc -std=c99 -fsanitize=undefined -fno-strict-overflow -fno-sanitize-recover=all -Wall -Wextra -pedantic -gdwarf-2 -g3  main_model.c model.c $(COMMON) $(SCHEDULE) $(UTIL) -lm -o run_ibm

clean:
	rm -f *.o
	rm -rf *.dSYM
	rm -rf tests/*.dSYM
	rm -f run_*
	rm -f tests/run_*
	rm -f *~
