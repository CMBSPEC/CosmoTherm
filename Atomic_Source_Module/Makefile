DEV_DIR = ./Development

#RUNSCINET = yes
RUNSCINET =

all: 
	make -f Makefile.in RUNSCINET=$(RUNSCINET) DEV_DIR=$(DEV_DIR)

lib: 
	make -f Makefile.in RUNSCINET=$(RUNSCINET) DEV_DIR=$(DEV_DIR) lib

clean:
	rm -f *.o

cleanall:
	rm -f *.o *~ Source_term

cleanallDEV:
	rm -f *.o *~ Source_term
	rm -f $(DEV_DIR)/*.o $(DEV_DIR)/*.~
	rm -f $(DEV_DIR)/Definitions/*.o $(DEV_DIR)/Definitions/*.~
	rm -f $(DEV_DIR)/Simple_routines/*.o $(DEV_DIR)/Simple_routines/*.~
	rm -f $(DEV_DIR)/Hydrogenic/*.o $(DEV_DIR)/Hydrogenic/*~
	rm -f $(DEV_DIR)/Line_profiles/*.o $(DEV_DIR)/Line_profiles/*~
	rm -f $(DEV_DIR)/Integration/*.o $(DEV_DIR)/Integration/*~
	rm -f $(DEV_DIR)/Cosmology/*.o $(DEV_DIR)/Cosmology/*.~
	cd $(DEV_DIR)/Cosmology/Recfast++/; make tidy;

tidy: cleanallDEV

wipeDS:
	find . -type f -name \.DS_Store -print | xargs rm

plugin:
	make -f Makefile.plugin all
