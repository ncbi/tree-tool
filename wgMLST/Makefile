CODE_DIR=$(shell pwd)/../..
include ../MakeRules
CPPFLAGS = $(OptCPPFLAGS) 
#CPPFLAGS = $(DebugCPPFLAGS)

ifdef AT_NCBI
  CPPFLAGS += -Werror
endif




############################### Programs ################################

all: \
  wgMLST_qc


wgMLST_qc.o: $(NUMERIC_HPP) $(TSV_DIR)/tsv.hpp
wgMLST_qcOBJS=wgMLST_qc.o $(NUMERIC_OBJ) $(TSV_DIR)/tsv.o
wgMLST_qc: $(wgMLST_qcOBJS)
	$(CXX) -o $@ $(wgMLST_qcOBJS) $(LIBS)
	$(ECHO)

