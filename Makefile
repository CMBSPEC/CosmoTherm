#============================================================================================
# definitions
#============================================================================================
DEV_DIR = ./Development

MAKE_COMMAND = make -f Makefile.in

#============================================================================================
# rules
#============================================================================================
all: 
	$(MAKE_COMMAND) all

lib: 
	$(MAKE_COMMAND) lib

bin: 
	$(MAKE_COMMAND) bin
	
convertAniso: 
	$(MAKE_COMMAND) convertAniso

Analyticmu: 
	$(MAKE_COMMAND) Analyticmu

pub:
	make -f Makefile.pub all

pubtar:
	make -f Makefile.pub tarball
	
#============================================================================================
# rules to clean up
#============================================================================================
clean:
	rm -f *.o
	rm -f ./Modules/*.o 

cleanPDE:
	rm -f ./PDE_Setup/*.o ./PDE_Setup/*~

cleanall:
	rm -f *.o *~ CosmoTherm libCosmoTherm.a
	rm -f ./Modules/*.o ./Modules/*~
	make cleanPDE

cleanallDEV:
	make cleanall
	rm -f $(DEV_DIR)/*.o $(DEV_DIR)/*.~
	rm -f $(DEV_DIR)/Definitions/*.o $(DEV_DIR)/Definitions/*.~
	rm -f $(DEV_DIR)/Simple_routines/*.o $(DEV_DIR)/Simple_routines/*.~
	rm -f $(DEV_DIR)/Cosmology/*.o $(DEV_DIR)/Cosmology/*.~
	rm -f $(DEV_DIR)/Anisotropies/*.o $(DEV_DIR)/Anisotropies/*.~
	rm -f $(DEV_DIR)/Hydrogenic/*.o $(DEV_DIR)/Hydrogenic/*~
	rm -f $(DEV_DIR)/Line_profiles/*.o $(DEV_DIR)/Line_profiles/*~
	rm -f $(DEV_DIR)/Integration/*.o $(DEV_DIR)/Integration/*~
	rm -f $(DEV_DIR)/ODE_PDE_Solver/*.o $(DEV_DIR)/ODE_PDE_Solver/*~
	rm -f $(DEV_DIR)/Compton_Kernel/*.o $(DEV_DIR)/Compton_Kernel/*~
	rm -f $(DEV_DIR)/Bremsstrahlung/*.o $(DEV_DIR)/Bremsstrahlung/*~
	cd $(DEV_DIR)/Cosmology/Recfast++/; make tidy;
	cd $(DEV_DIR)/Atomic_Source_term/; make clean;

tidy:
	make cleanallDEV

wipeDS:
	find . -type f -name \.DS_Store -print | xargs rm
