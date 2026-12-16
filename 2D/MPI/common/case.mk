ifndef DIR0
$(error DIR0 must point to the repository root before including case.mk)
endif

ifndef CASE_SRCS
$(error CASE_SRCS must list the case-specific source files)
endif

include $(DIR0)/Makefile.inc

MPI2D_COMMON := ../common
ROOT_COMMON := $(DIR0)/common
ROOT_MPI := $(DIR0)/mpi
DIRL := $(DIR0)
OBJDIR ?= build
TARGET ?= a.out
DATADIR ?= dat
HALL ?= 0
DISSIPATION ?= 0
GRAVITY ?= 0

ifneq ($(HALL),0)
ifneq ($(HALL),1)
$(error HALL must be either 0 or 1)
endif
endif
ifneq ($(DISSIPATION),0)
ifneq ($(DISSIPATION),1)
$(error DISSIPATION must be either 0 or 1)
endif
endif
ifneq ($(GRAVITY),0)
ifneq ($(GRAVITY),1)
$(error GRAVITY must be either 0 or 1)
endif
endif

COMMON_NAMES ?= mhd2d_class mhd2d_solve
ifeq ($(HALL),1)
COMMON_NAMES += hmhd2d_class hmhd2d_solve hmhd2d_electric
endif
ifeq ($(DISSIPATION),1)
COMMON_NAMES += dmhd2d_class
endif
ifeq ($(GRAVITY),1)
COMMON_NAMES += gmhd2d_class
endif

CASE_OBJS := $(addprefix $(OBJDIR)/case_,$(CASE_SRCS:.cpp=.o))
COMMON_OBJS := $(addprefix $(OBJDIR)/common_,$(addsuffix .o,mhd2d_control $(COMMON_NAMES)))
OBJS := $(CASE_OBJS) $(COMMON_OBJS)
DEPS := $(OBJS:.o=.d)

# Compile shared sources separately for each case, using that case's mymacros.hpp.
CPPFLAGS += -I. -I$(MPI2D_COMMON) -I$(ROOT_COMMON) -I$(ROOT_MPI)
LDFLAGS += -L$(DIRL)
LDLIBS += -lm -l$(LIBNAME) -l$(LIBMPI)
LIBRARIES := $(DIRL)/lib$(LIBNAME).a $(DIRL)/lib$(LIBMPI).a

.PHONY: all clean cdata

all: $(TARGET)

$(TARGET): $(OBJS) $(LIBRARIES)
	$(MPICXX) $(LDFLAGS) $(OBJS) $(LDLIBS) -o $@

$(OBJDIR):
	mkdir -p $@

$(OBJDIR)/case_%.o: %.cpp | $(OBJDIR)
	$(MPICXX) $(CPPFLAGS) $(CXXFLAGS) -c $< -o $@

$(OBJDIR)/common_%.o: $(MPI2D_COMMON)/%.cpp | $(OBJDIR)
	$(MPICXX) $(CPPFLAGS) $(CXXFLAGS) -c $< -o $@

$(DIRL)/lib$(LIBNAME).a:
	$(MAKE) -C $(DIRL)/common

$(DIRL)/lib$(LIBMPI).a:
	$(MAKE) -C $(DIRL)/mpi

clean:
	$(RM) $(TARGET) $(OBJS) $(DEPS)

cdata:
	$(RM) $(DATADIR)/*.dat

-include $(DEPS)
