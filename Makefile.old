#============================================================================================
# definitions
#============================================================================================
TOOLS_DIR = ./Tools

MAKE_COMMAND = make -f Makefile.in TOOLS_DIR=$(TOOLS_DIR)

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

Python:
	$(MAKE_COMMAND) Python
	
#============================================================================================
# rules to clean up
#============================================================================================
clean:
	rm -f *.o	
	rm -f *.so
	rm -f ./CosmoTherm_Plugins/*.o 
	rm -f ./Measurements/*.o

cleanPDE:
	cd ./Thermalization_Module/; rm -f *.o *~;
	cd ./Thermalization_Module/Thermalization_Tools/; rm -f *.o *~;

cleanFH:
	rm -f ./frequency_hierarchy_module/*.o ./frequency_hierarchy_module/*.~
	rm -f ./frequency_hierarchy_module/FH_Tools/*.o ./frequency_hierarchy_module/FH_Tools/*.~

cleanall:
	rm -f *.o *.so *~ CosmoTherm libCosmoTherm.a
	rm -f ./CosmoTherm_Plugins/*.o ./CosmoTherm_Plugins/*~
	rm -f ./Measurements/*.o ./Measurements/*~
	make cleanPDE
	rm -f ./Anisotropy_Module/*.o ./Anisotropy_Module/*.~
	rm -f ./Anisotropy_Module/GW_Module/*.o ./Anisotropy_Module/GW_Module/*.~
	rm -f ./Anisotropy_Module/T2_Module/*.o ./Anisotropy_Module/T2_Module/*.~
	rm -f ./Anisotropy_Module/k-windows/*.o ./Anisotropy_Module/k-windows/*.~
	cd ./Atomic_Source_Module/; make clean;
	make cleanFH;

cleanallDEV:
	make cleanall
	rm -f $(TOOLS_DIR)/*.o $(TOOLS_DIR)/*.~
	rm -f $(TOOLS_DIR)/Definitions/*.o $(TOOLS_DIR)/Definitions/*.~
	rm -f $(TOOLS_DIR)/Simple_routines/*.o $(TOOLS_DIR)/Simple_routines/*.~
	rm -f $(TOOLS_DIR)/Cosmology/*.o $(TOOLS_DIR)/Cosmology/*.~
	rm -f $(TOOLS_DIR)/Hydrogenic/*.o $(TOOLS_DIR)/Hydrogenic/*~
	rm -f $(TOOLS_DIR)/Line_profiles/*.o $(TOOLS_DIR)/Line_profiles/*~
	rm -f $(TOOLS_DIR)/Integration/*.o $(TOOLS_DIR)/Integration/*~
	rm -f $(TOOLS_DIR)/ODE_PDE_Solver/*.o $(TOOLS_DIR)/ODE_PDE_Solver/*~
	rm -f $(TOOLS_DIR)/Compton_Kernel/*.o $(TOOLS_DIR)/Compton_Kernel/*~
	rm -f $(TOOLS_DIR)/Bremsstrahlung/*.o $(TOOLS_DIR)/Bremsstrahlung/*~
	rm -f $(TOOLS_DIR)/CSpack/*.o $(TOOLS_DIR)/CSpack/*~ $(TOOLS_DIR)/CSpack/*.a
	rm -f $(TOOLS_DIR)/Global_21cm_modelling/*.o $(TOOLS_DIR)/Global_21cm_modelling/*~
	rm -f $(TOOLS_DIR)/Xe_PCA/*.o $(TOOLS_DIR)/Xe_PCA/*~
	cd $(TOOLS_DIR)/Cosmology/Recfast++/; make tidy;

tidy:
	make cleanallDEV

wipeDS:
	find . -type f -name \.DS_Store -print | xargs rm
