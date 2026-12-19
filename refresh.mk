### REFRESH group macros - v.1.0.31 (2026-11-20)

COMMA := ,

# git used by the macros below; on WSL with the sources on a Windows drive (/mnt/c, /mnt/e, ...) Windows git is much faster:
# make GIT=git.exe ...
GIT ?= git

# INIT_SUBMODULES_FAST checks the submodules only if this file is missing or older than .gitmodules
# (it is in obj/, so make clean removes it), or with make CHECK_SUBMODULES=true
SUBMODULES_STAMP ?= obj/.submodules_ok

### Macros for initialization
define INIT_GLOBALS
	$(info *** Initialization of global values ***)
	$(eval INCLUDE_DIRS:=-I.)
	$(eval REFRESH_DIR:=)
	$(eval LIBRARY_FILES:=)
	$(eval LINKER_DIRS:=)
	$(eval C_FLAGS:=)
	$(eval CPP_FLAGS:=)
	$(eval PY_FLAGS:=)
	$(eval DEFINE_FLAGS:=)
	$(eval LINKER_FLAGS:=)
	$(eval CMAKE_OSX_FIX:=)
	$(eval CMAKE_CMD:=cmake)
	$(eval WASM_LINK_FLAGS:=)
	$(eval COMPILER_ALLOWED:=)
	$(eval TYPE?=release)
	$(eval PREBUILD_JOBS:=)
	$(eval SRC_DIR:=./src)
	$(eval OBJ_DIR:=./obj)
	$(eval OUT_BIN_DIR:=./bin)
	$(eval AR?=ar)
	$(eval NASM?=nasm)
endef

### Macros for 3rd-party libraries registration
# Add zlib-ng
define ADD_ZLIB_NG
	$(if $(filter wasm32,$(ARCH_TYPE)), \
		$(info *** Skipping zlib-ng for WebAssembly ***), \
		$(info *** Adding zlib-ng ***) \
		$(eval ZLIB_DIR:=$(1)) \
		$(eval ZLIB_A_DIR:=$(1)/build-g++/zlib-ng) \
		$(eval ZLIB_A:=$(ZLIB_A_DIR)/libz-ng.a) \
		$(eval INCLUDE_DIRS+=-I$(ZLIB_DIR)/build-g++ -I$(ZLIB_DIR)/build-g++/zlib-ng) \
		$(eval LIBRARY_FILES+=$(ZLIB_A)) \
		$(eval LINKER_DIRS+=-L $(ZLIB_A_DIR)) \
		$(eval PREBUILD_JOBS+=zlib-ng) \
		$(eval zlib-ng: $(ZLIB_A)) \
		$(eval $(ZLIB_A) : ; \
			cd $(ZLIB_DIR) && $(CMAKE_CMD) $(CMAKE_OSX_FIX) -DCMAKE_CXX_COMPILER=$(CXX) -DCMAKE_C_COMPILER=$(CC) -B build-g++/zlib-ng -S . -DZLIB_COMPAT=OFF -DWITH_GZFILEOP=ON; cmake --build build-g++/zlib-ng --config Release) \
	)
endef

# Propose zlib-ng (to be considered by CHOOSE_...)
define PROPOSE_ZLIB_NG
	$(info *** Proposing zlib-ng ***)
	$(eval ZLIB_DIR:=$(1))
	$(eval ZLIB_A_DIR:=$(1)/build-g++/zlib-ng)
	$(eval ZLIB_A:=$(ZLIB_A_DIR)/libz-ng.a)

	$(eval zlib-ng: $(ZLIB_A))
	$(eval $(ZLIB_A) : ; \
		cd $(ZLIB_DIR) && $(CMAKE_CMD) $(CMAKE_OSX_FIX) -DCMAKE_CXX_COMPILER=$(CXX) -DCMAKE_C_COMPILER=$(CC) -B build-g++/zlib-ng -S . -DZLIB_COMPAT=OFF -DWITH_GZFILEOP=ON \
		-DBUILD_SHARED_LIBS=OFF -DZLIB_ENABLE_TESTS=OFF -DZLIBNG_ENABLE_TESTS=OFF -DWITH_GTEST=OFF; \
		cmake --build build-g++/zlib-ng --config Release)
endef

# Propose isa-l (to be considered by CHOOSE_...)
define PROPOSE_ISAL
	$(if $(filter wasm32,$(ARCH_TYPE)), \
		$(info *** Skipping isa-l for WebAssembly ***), \
		$(info *** Proposing isal ***) \
		$(eval ISAL_DIR:=$(1)) \
		$(eval ISAL_A_DIR:=$(1)/bin) \
		$(eval ISAL_A:=$(1)/bin/isa-l.a) \
		$(eval isa-l: $(ISAL_A)) \
		$(eval $(ISAL_A) : ; \
			cd $(ISAL_DIR) && $(MAKE) -f Makefile.unx) \
	)
endef

# Add libdeflate
define ADD_LIBDEFLATE
	$(info *** Adding libdeflate ***)
	$(eval INCLUDE_DIRS+=-I$(1))
	$(eval LIBDEFLATE_DIR:=$(1))
	$(eval LIBDEFLATE_A_DIR:=$(1))
	$(if $(filter wasm32,$(ARCH_TYPE)), \
		$(eval LIBDEFLATE_BUILD_DIR:=build-wasm), \
		$(eval LIBDEFLATE_BUILD_DIR:=build) \
	)
	$(eval LIBDEFLATE_A:=$(1)/$(LIBDEFLATE_BUILD_DIR)/libdeflate.a)
	$(eval LIBRARY_FILES+=$(LIBDEFLATE_A))
	$(eval LINKER_DIRS+=-L $(LIBDEFLATE_A_DIR))
	$(call TEST_SOFT,cmake)
	$(eval PREBUILD_JOBS+=libdeflate)

	$(eval libdeflate: $(LIBDEFLATE_A))
	$(eval $(LIBDEFLATE_A): ; \
		cd $(LIBDEFLATE_DIR) && $(CMAKE_CMD) $(CMAKE_OSX_FIX) -DCMAKE_CXX_COMPILER=$(CXX) -DCMAKE_C_COMPILER=$(CC) -DLIBDEFLATE_BUILD_SHARED_LIB=OFF -DLIBDEFLATE_BUILD_GZIP=OFF -B $(LIBDEFLATE_BUILD_DIR) && cmake --build $(LIBDEFLATE_BUILD_DIR))
endef

# Add rapidgzip
define ADD_RAPIDGZIP
	$(info *** Adding rapidgzip ***)
	$(eval INCLUDE_DIRS+=-I$(1)/src)
	$(eval INCLUDE_DIRS+=-I$(3RD_PARTY_DIR)/refresh/compression/lib/zlib_wrapper)
	$(eval CPP_FLAGS+=-fconstexpr-ops-limit=99000100)
endef

# Add zstd
define ADD_LIBZSTD
	$(info *** Adding libzstd ***)
	$(eval INCLUDE_DIRS+=-I$(1)/lib)
	$(eval LIBZSTD_DIR:=$(1))
	$(eval LIBZSTD_A_DIR:=$(1))
	$(eval LIBZSTD_A:=$(1)/lib/libzstd.a)
	$(eval LIBRARY_FILES+=$(LIBZSTD_A))
	$(eval LINKER_DIRS+=-L $(LIBZSTD_A_DIR))
	$(eval PREBUILD_JOBS+=libzstd)

	$(eval libzstd: $(LIBZSTD_A))
	$(eval $(LIBZSTD_A): ; \
		cd $(LIBZSTD_DIR) && $(MAKE))
endef

# Add agc
define ADD_AGC
	$(info *** Adding agc ***)
	$(eval INCLUDE_DIRS+=-I$(1)/src/lib-cxx)
	$(eval AGC_DIR:=$(1))
	$(eval LIBAGC_A_DIR:=$(1)/bin)
	$(eval LIBAGC_A:=$(1)/bin/libagc.a)
	$(eval LIBRARY_FILES+=$(LIBAGC_A))
	$(eval LINKER_DIRS+=-L $(LIBAGC_A_DIR))
	$(eval PREBUILD_JOBS+=agc)

	$(eval agc: $(LIBAGC_A))
	$(eval $(LIBAGC_A): ; \
		cd $(AGC_DIR) && $(MAKE) libagc)
endef

# Add mimalloc
define ADD_MIMALLOC
	$(if $(filter wasm32,$(ARCH_TYPE)), \
		$(info *** Skipping mimalloc for WebAssembly ***), \
		$(info *** Adding mimalloc ***) \
		$(eval MIMALLOC_INCLUDE_DIR:=$(1)/include) \
		$(eval INCLUDE_DIRS+=-I$(1)/include) \
		$(eval MIMALLOC_DIR:=$(1)) \
		$(eval MIMALLOC_OBJ:=$(1)/mimalloc.o) \
		$(eval PREBUILD_JOBS+=mimalloc_obj) \
		$(eval mimalloc_obj: $(MIMALLOC_OBJ)) \
		$(eval $(MIMALLOC_OBJ): ; \
			$(CXX) -DMI_MALLOC_OVERRIDE -O3 -DNDEBUG -fPIC -Wall -Wextra -Wno-unknown-pragmas \
			-fvisibility=hidden -ftls-model=initial-exec -fno-builtin-malloc -c -I $(MIMALLOC_INCLUDE_DIR) \
			$(MIMALLOC_DIR)/src/static.c -o $(MIMALLOC_OBJ)) \
	)
endef

# Add cdflib
define ADD_CDFLIB
	$(info *** Adding cdflib ***)
	$(eval CDFLIB_INCLUDE_DIR:=$(1))
	$(eval INCLUDE_DIRS+=-I$(1))
	$(eval CDFLIB_DIR:=$(1))
	$(eval CDFLIB_OBJ:=$(1)/cdflib.cpp.o)
	$(eval PREBUILD_JOBS+=cdflib_obj)

	$(eval cdflib_obj: $(CDFLIB_OBJ))
	$(eval $(CDFLIB_OBJ): ; \
		cd $(CDFLIB_DIR) && $(CXX) $(CPP_FLAGS) $(OPTIMIZATION_FLAGS) $(DEFINE_FLAGS) $(INCLUDE_DIRS) -c cdflib.cpp -o cdflib.cpp.o)
endef

# Add REFRESH - parallel queues monitor
define ADD_REFRESH_PARALLEL_QUEUES_MONITOR
	$(info *** Adding refresh - parallel queues monitor ***)
	$(eval REFRESH_PARALLEL_QUEUES_MONITOR_DIR:=$(1)/refresh/parallel_queues/lib/)
	$(eval REFRESH_PARALLEL_QUEUES_MONITOR_OBJ:=$(1)/refresh/parallel_queues/lib/parallel-queues-monitor.cpp.o)
	$(eval PREBUILD_JOBS+=refresh_parallel_queues_monitor_obj)
	$(eval refresh_parallel_queues_monitor_obj: $(REFRESH_PARALLEL_QUEUES_MONITOR_OBJ))
	$(eval $(REFRESH_PARALLEL_QUEUES_MONITOR_OBJ): ; \
		cd $(REFRESH_PARALLEL_QUEUES_MONITOR_DIR) && $(CXX) $(CPP_FLAGS) $(OPTIMIZATION_FLAGS) $(DEFINE_FLAGS) $(INCLUDE_DIRS) -c parallel-queues-monitor.cpp -o parallel-queues-monitor.cpp.o)
endef

# Add RADULS
# The third parameter is required record len
# raduls own makefile handles how to rebuild depending on this value
# so it will not rebuild if it already have build for given record length
# but we need to force running it so we use additional RADULS_FORCE rule
define ADD_RADULS
	$(info *** Adding Raduls ***)
	$(eval RADULS_DIR:=$(1)/Raduls)
	$(eval RADULS_A:=$(1)/Raduls/libraduls.a)
	$(eval INCLUDE_DIRS+=-I$(1)/Raduls)
	$(eval LIBRARY_FILES+=$(RADULS_A))
	$(eval LINKER_DIRS+=-L$(1)/Raduls)
	$(eval PREBUILD_JOBS+=raduls)

	$(eval raduls: $(RADULS_A))
	$(eval $(RADULS_A): RADULS_FORCE ; \
		cd $(RADULS_DIR) && $(MAKE) -j RADULS_DISPATCH_ONLY_REC_SIZE=true RADULS_MAX_REC_SIZE_IN_BYTES=$(strip $(2)) libraduls.a)
	$(eval RADULS_FORCE:)
endef

# Add RADULS-inplace
define ADD_RADULS_INPLACE
	$(info *** Adding raduls-inplace ***)
	$(eval INCLUDE_DIRS+=-I$(1)/Raduls)
	$(eval RADULS_INPLACE_DIR:=$(1)/Raduls)
	$(eval RADULS_INPLACE_A_DIR:=$(1)/Raduls)
	$(eval RADULS_INPLACE_A:=$(1)/Raduls/libraduls.a)
	$(eval LIBRARY_FILES+=$(RADULS_INPLACE_A))
	$(eval LINKER_DIRS+=-L $(RADULS_INPLACE_A_DIR))
	$(eval PREBUILD_JOBS+=raduls-inplace)

	$(eval raduls-inplace: $(RADULS_INPLACE_A))
	$(eval $(RADULS_INPLACE_A) : ; \
		cd $(RADULS_INPLACE_DIR) && $(MAKE))
endef

# Add igraph
define ADD_IGRAPH
	$(if $(filter wasm32,$(ARCH_TYPE)), \
		$(info *** Skipping igraph for WebAssembly ***), \
		$(info *** Adding igraph ***) \
		$(eval INCLUDE_DIRS+=-I$(1)/include -I$(1)/build/include) \
		$(eval IGRAPH_DIR:=$(1)) \
		$(eval IGRAPH_A_DIR:=$(1)/build/src) \
		$(eval IGRAPH_A:=$(IGRAPH_A_DIR)/libigraph.a) \
		$(eval LIBRARY_FILES+=$(IGRAPH_A)) \
		$(eval LINKER_DIRS+=-L $(IGRAPH_A_DIR)) \
		$(eval IGRAPH_TARGET:=igraph) \
		$(call TEST_SOFT,cmake) \
		$(call TEST_SOFT,bison) \
		$(call TEST_SOFT,flex) \
		$(eval PREBUILD_JOBS+=igraph) \
		$(eval igraph: $(IGRAPH_A)) \
		$(eval $(IGRAPH_A): ; \
			$(if $(filter Darwin,$(OS_TYPE)), \
				$(eval IEEE754_DOUBLE_ENDIANNESS_MATCHES_FIX:=-DIEEE754_DOUBLE_ENDIANNESS_MATCHES=TRUE), \
				$(eval IEEE754_DOUBLE_ENDIANNESS_MATCHES_FIX:=) \
			) \
			mkdir -p $(IGRAPH_DIR)/build && $(CMAKE_CMD) $(CMAKE_OSX_FIX) $(IEEE754_DOUBLE_ENDIANNESS_MATCHES_FIX) -DCMAKE_CXX_COMPILER=$(CXX) -DCMAKE_C_COMPILER=$(CC) -S $(IGRAPH_DIR) -B $(IGRAPH_DIR)/build && cmake --build $(IGRAPH_DIR)/build ) \
	)
endef

# Add SBWT
define ADD_SBWT
	$(if $(filter wasm32,$(ARCH_TYPE)), \
		$(info *** Skipping SBWT for WebAssembly ***), \
		$(info *** Adding SBWT ***) \
		$(eval INCLUDE_DIRS+=-I$(1)/include -I$(1)/sdsl-lite/include -I$(1)/SeqIO/include -I$(1)/build/external/sdsl-lite/build/external/libdivsufsort/include/) \
		$(eval SBWT_DIR:=$(1)) \
		$(eval SBWT_A_DIR:=$(1)/build) \
		$(eval SBWT_A:=$(SBWT_A_DIR)/libsbwt_static.a) \
		$(eval SBWT_SDSL_A:=$(SBWT_A_DIR)/external/sdsl-lite/build/lib/libsdsl.a) \
		$(eval SBWT_KMC_CORE_A:=$(SBWT_A_DIR)/external/KMC/build/libkmc_core.a) \
		$(eval SBWT_KMC_TOOLS_A:=$(SBWT_A_DIR)/external/KMC/build/libkmc_tools.a) \
		$(eval LIBRARY_FILES+=$(SBWT_A) $(SBWT_SDSL_A) $(SBWT_KMC_CORE_A) $(SBWT_KMC_TOOLS_A)) \
		$(eval LINKER_DIRS+=-L $(SBWT_A_DIR)) \
		$(eval PREBUILD_JOBS+=sbwt) \
		$(eval sbwt: $(SBWT_A) $(SBWT_SDSL_A) $(SBWT_KMC_CORE_A) $(SBWT_KMC_TOOLS_A)) \
		$(eval $(SBWT_A): ; \
			mkdir -p $(SBWT_DIR)/build && cd $(SBWT_DIR)/build && $(CMAKE_CMD) $(CMAKE_OSX_FIX) -DCMAKE_CXX_COMPILER=$(CXX) -DCMAKE_C_COMPILER=$(CC) .. -DMAX_KMER_LENGTH=32 && $(MAKE) -j) \
		$(eval $(SBWT_SDSL_A) : $(SBWT_A)) \
		$(eval $(SBWT_KMC_CORE_A) : $(SBWT_A)) \
		$(eval $(SBWT_KMC_TOOLS_A) : $(SBWT_A)) \
	)
endef

# Add chemfiles
define ADD_CHEMFILES
	$(if $(filter wasm32,$(ARCH_TYPE)), \
		$(info *** Skipping chemfiles for WebAssembly ***), \
		$(info *** Adding chemfiles ***) \
		$(eval CHEMFILES_DIR:=$(1)) \
		$(eval CHEMFILES_A_DIR:=$(1)/build) \
		$(eval CHEMFILES_A:=$(CHEMFILES_A_DIR)/libchemfiles.a) \
		$(eval INCLUDE_DIRS+=-I$(CHEMFILES_DIR)/build/include -I$(CHEMFILES_DIR)/include/) \
		$(eval LIBRARY_FILES+=$(CHEMFILES_A)) \
		$(eval LINKER_DIRS+=-L $(CHEMFILES_A_DIR)) \
		$(eval PREBUILD_JOBS+=chemfiles) \
		$(eval chemfiles: $(CHEMFILES_A)) \
		$(eval .PHONY: chemfiles_build_force) \
		$(eval chemfiles_build_force: ; \
			mkdir -p $(CHEMFILES_DIR)/build && cd $(CHEMFILES_DIR)/build && $(CMAKE_CMD) -DCMAKE_CXX_FLAGS="-DCHEMFILES_DONT_USE_MMAP" $(CMAKE_OSX_FIX) -DCMAKE_CXX_COMPILER=$(CXX) -DCMAKE_C_COMPILER=$(CC) .. && cmake --build . -j) \
		$(eval $(CHEMFILES_A) : chemfiles_build_force) \
	)
endef

# Add hwloc
define ADD_HWLOC
	$(info *** Adding hwloc ***)
	$(eval HWLOC_DIR:=$(abspath $(1)))
	$(eval HWLOC_A_DIR:=$(HWLOC_DIR)/build)
	$(eval HWLOC_A:=$(HWLOC_A_DIR)/lib/libhwloc.a)
	$(eval INCLUDE_DIRS+=-I$(HWLOC_A_DIR)/include)
	$(eval LIBRARY_FILES+=$(HWLOC_A))
	$(eval LINKER_FLAGS+=$(if $(filter Darwin,$(OS_TYPE)),-framework CoreFoundation -framework IOKit))
	$(eval LINKER_DIRS+=-L $(HWLOC_A_DIR))
	$(eval PREBUILD_JOBS+=hwloc)
	$(eval DUMMY_TOOLS := ACLOCAL=: AUTOCONF=: AUTOHEADER=: AUTOMAKE=:)

	$(eval hwloc: $(HWLOC_A))
	$(eval $(HWLOC_A) : ; \
		cd $(HWLOC_DIR) && \
		$(abspath $(1))/configure --prefix="$(HWLOC_A_DIR)" --enable-static --disable-shared --disable-opencl --disable-cuda --disable-libxml2 --disable-pci && \
		$(MAKE) -C . $(DUMMY_TOOLS) -j && \
		$(MAKE) -C . $(DUMMY_TOOLS) install)
endef

# Add oneTBB
define ADD_ONETBB
	$(if $(filter wasm32,$(ARCH_TYPE)), \
		$(info *** Skipping oneTBB for WebAssembly ***), \
		$(info *** Adding oneTBB ***) \
		$(eval TBB_DIR:=$(abspath $(1))) \
		$(eval TBB_BUILD_DIR:=$(TBB_DIR)/build_gcc) \
		$(eval TBB_INST_DIR:=$(TBB_DIR)/install_gcc) \
		$(eval TBB_A:=$(TBB_INST_DIR)/lib/libtbb.a) \
		$(eval INCLUDE_DIRS+=-I$(TBB_DIR)/include) \
		$(eval LIBRARY_FILES+=$(TBB_A)) \
		$(eval LINKER_DIRS+=-L $(TBB_INST_DIR)) \
		$(eval PREBUILD_JOBS+=oneTBB) \
		$(eval oneTBB: $(TBB_A)) \
		$(eval $(TBB_A) : ; \
			mkdir -p $(TBB_BUILD_DIR) && cd $(TBB_BUILD_DIR) && \
			$(CMAKE_CMD) $(TBB_DIR) \
					-DCMAKE_BUILD_TYPE=Release \
					-DBUILD_SHARED_LIBS=OFF \
					-DTBB_TEST=OFF \
					-DTBB_STRICT=OFF \
					-DTBB_HWLOC_CONFIG=ON \
					-DHWLOC_ROOT="$(HWLOC_A_DIR)" \
					-DCMAKE_INSTALL_PREFIX="$(TBB_INST_DIR)" && \
				$(MAKE) -j && $(MAKE) install) \
	)
endef

# Add Pybind11
define ADD_PYBIND11
	$(eval PYBIND11_DIR:=$(1))
	$(eval INCLUDE_DIRS+=-I$(PYBIND11_DIR))
	$(eval INCLUDE_DIRS+=-I $(shell python3 -c "import sysconfig;print(sysconfig.get_paths()['include'])"))
	$(eval PY_EXTENSION_SUFFIX:=$(shell python3-config --extension-suffix))
endef

# Add REFRESH libs
define ADD_REFRESH_LIB
	$(info *** Adding REFRESH libs ***)
	$(eval REFRESH_DIR:=-I$(1))
endef

# Add StatsLib
define ADD_STATS_LIB
	$(info *** Adding StatsLib ***)
	$(eval INCLUDE_DIRS+=-I$(1)/include)
endef

# Add Annoy 
define ADD_ANNOY_LIB
	$(info *** Adding Annoy lib ***)
	$(eval INCLUDE_DIRS+=-I$(1)/include)
endef

# Add hnswlib
define ADD_HNSWLIB
	$(info *** Adding hnswlib ***)
	$(eval INCLUDE_DIRS+=-I$(1))
endef

# Add umappp lib
define ADD_UMAPPP_LIB
	$(info *** Adding UMAPPP lib ***)
	$(eval INCLUDE_DIRS+=-I$(1)/include)
endef

# Add CppIrlba lib
define ADD_CPPIRLBA_LIB
	$(info *** Adding CppIrlba lib ***)
	$(eval INCLUDE_DIRS+=-I$(1)/include)
endef

# Add CppKmeans lib
define ADD_CPPKMEANS_LIB
	$(info *** Adding CppIrlba lib ***)
	$(eval INCLUDE_DIRS+=-I$(1)/include)
endef

# Add aarand lib
define ADD_AARAND_LIB
	$(info *** Adding aarand lib ***)
	$(eval INCLUDE_DIRS+=-I$(1)/include)
endef

# Add knncolle lib
define ADD_KNNCOLLE_LIB
	$(info *** Adding knncolle lib ***)
	$(eval INCLUDE_DIRS+=-I$(1)/include)
endef

# Add Eigen lib
define ADD_EIGEN_LIB
	$(info *** Adding Eigen lib ***)
	$(eval INCLUDE_DIRS+=-I$(1))
endef

# Add ips4o (header-only). ips4o::parallel::sort needs TBB (tbb::concurrent_queue
# in its scheduler) and libatomic for 16-byte CAS, so ADD_HWLOC + ADD_ONETBB must
# be called before this and TBB/HWLOC libs must already be in LIBRARY_FILES.
define ADD_IPS4O
	$(info *** Adding ips4o ***)
	$(eval INCLUDE_DIRS+=-I$(1)/include)
	$(eval LINKER_FLAGS+=-latomic)
endef

# Add NASM
# Idea is that if in Makefile ADD_NASM is called it will override the system one
define ADD_NASM
	$(info *** Adding NASM ***)
	$(eval export PATH := $(abspath $(1)):$(PATH))
	$(if $(filter x86_64,$(ARCH_TYPE)), \
		$(eval dummy_install_nasm:=$(shell \
			if [ ! -f $(1)/nasm ]; then \
				cd $(1) && ./autogen.sh && ./configure && $(MAKE) -j; \
			fi) \
		) \
		$(eval NASM:=$(1)/nasm) \
	)
endef

### Macros configuring compiler/linker flags
# Add os-specific flags for static linking
define SET_STATIC
	$(if $(filter true,$(1)), \
		$(if $(filter Darwin,$(OS_TYPE)), \
			$(eval STATIC_LFLAGS:=-static-libgcc -static-libstdc++ -pthread), \
			$(if $(filter x86_64,$(ARCH_TYPE)), \
				$(eval STATIC_LFLAGS:=-static -Wl,--whole-archive -lpthread -Wl,--no-whole-archive), \
				$(eval STATIC_LFLAGS:=-static -Wl,--whole-archive -lpthread -Wl,--no-whole-archive) \
			)
		)
	)
endef

# Add C, C++ standards
define SET_C_CPP_STANDARDS
	$(eval C_STD:=$(1))
	$(eval CPP_STD:=$(2))
endef

# Define allowed compiler version and type
define SET_COMPILER_VERSION_ALLOWED
	$(eval COMPILER_VERSION_$(strip $(1))_$(strip $(2))_MIN:=$(strip $(3)))
	$(eval COMPILER_VERSION_$(strip $(1))_$(strip $(2))_MAX:=$(strip $(4)))
	$(eval COMPILER_ALLOWED+=COMPILER_VERSION_$(strip $(1))_$(strip $(2)))
endef

# Set source, object and binary directories
define SET_SRC_OBJ_BIN
	$(eval SRC_DIR:=$(1))
	$(eval OBJ_DIR:=$(2))
	$(eval OUT_BIN_DIR:=$(3))
endef

# Set lib directories
define SET_3RD_PARTY
	$(eval 3RD_PARTY_DIR:=$(1))
endef

# *** Utility functions
define LESS_THAN
	$(if $(filter 0,$(shell [ $(1) -lt $(2) ]; echo $$?)),1,0)
endef

define GREATER_THAN
	$(if $(filter 0,$(shell [ $(1) -gt $(2) ]; echo $$?)),1,0)
endef

define IN_RANGE
	$(shell if [ $(COMP) -ge $(MIN) ] && [ $(COMP) -le $(MAX) ]; then echo 1; else echo 0; fi)
endef

define TEST_SOFT
	$(if $(shell command -v $(1) >/dev/null 2>&1 && echo found),, \
		$(error The required software '$(1)' is not installed or not in PATH))
endef

# Check Git commit id and set GIT_COMMIT macro for compilation rule
# "-dirty" is added only for uncommitted changes of this repository: changes in submodules (e.g. their build directories)
# are ignored (submodule.<name>.ignore=dirty for each submodule from .gitmodules); see also SET_GIT_COMMIT_PEDANTIC
define SET_GIT_COMMIT
	$(eval GIT_SUBMODULES_IGNORE_DIRTY:=$(shell test -f .gitmodules && $(GIT) config -f .gitmodules --get-regexp '^submodule\..*\.path$$' | sed -e 's/^submodule\.\(.*\)\.path .*/-c submodule.\1.ignore=dirty/' | tr -d '\r'))
	$(eval GIT_COMMIT:=$(shell $(GIT) $(GIT_SUBMODULES_IGNORE_DIRTY) describe --always --dirty | tr -d '\r'))
	$(eval DEFINE_FLAGS:=-DGIT_COMMIT=$(GIT_COMMIT))
endef

# As SET_GIT_COMMIT, but "-dirty" is added also for changes in submodules (including untracked files in them)
define SET_GIT_COMMIT_PEDANTIC
	$(eval GIT_COMMIT:=$(shell $(GIT) describe --always --dirty | tr -d '\r'))
	$(eval DEFINE_FLAGS:=-DGIT_COMMIT=$(GIT_COMMIT))
endef

# Prepare file variables
define LOAD_FILES
$(eval SRC_$(1)_DIR := $(SRC_DIR)/$(2))                              
$(eval OBJ_$(1)_DIR := $(OBJ_DIR)/$(2))                              
$(eval SRC_$(1) := $(wildcard $(SRC_$(1)_DIR)/*.cpp))         
$(eval OBJ_$(1) := $(patsubst $(SRC_$(1)_DIR)/%.cpp, $(OBJ_$(1)_DIR)/%.cpp.o, $(SRC_$(1)))) 
endef

# Dynamic creation of build rules
define DEFAULT_COMPILE_RULE =
$(OBJ_$(1)_DIR)/%.cpp.o: $(SRC_$(1)_DIR)/%.cpp | prebuild
	@mkdir -p $(OBJ_$(1)_DIR)
	$(CXX) $(CPP_FLAGS) $(OPTIMIZATION_FLAGS) $(DEFINE_FLAGS) $(INCLUDE_DIRS) -MMD -MF $$@.d -c $$< -o $$@
endef

# Dynamic creation of build rules for files in directory
define PREPARE_DEFAULT_COMPILE_RULE
# Source files
$(eval SRC_$(1)_DIR := $(SRC_DIR)/$(2))                              
$(eval OBJ_$(1)_DIR := $(OBJ_DIR)/$(2))                              
$(eval SRC_$(1) := $(wildcard $(SRC_$(1)_DIR)/*.cpp))         
$(eval OBJ_$(1) := $(patsubst $(SRC_$(1)_DIR)/%.cpp, $(OBJ_$(1)_DIR)/%.cpp.o, $(SRC_$(1)))) 
# Compilation rule
$(OBJ_$(1)_DIR)/%.cpp.o: $(SRC_$(1)_DIR)/%.cpp | prebuild
	mkdir -p $(OBJ_$(1)_DIR)
	$(CXX) $(3) $(CPP_FLAGS) $(OPTIMIZATION_FLAGS) $(ARCH_FLAGS) $(DEFINE_FLAGS) $(INCLUDE_DIRS) -MMD -MF $$@.d -c $$< -o $$@
# Dependency files
-include $(OBJ_$(1):.o=.o.d)
endef

# All files matching pattern $(2) (e.g. *.cpp) in directory $(1) and its subdirectories
RECURSIVE_WILDCARD = $(foreach d,$(wildcard $(1:=/*)),$(call RECURSIVE_WILDCARD,$(d),$(2)) $(filter $(subst *,%,$(2)),$(d)))

# As PREPARE_DEFAULT_COMPILE_RULE, but also for the .cpp files in subdirectories of the directory
# (objects in the same subdirectories of OBJ_DIR)
define PREPARE_DEFAULT_COMPILE_RULE_RECURSIVE
# Source files
$(eval SRC_$(1)_DIR := $(SRC_DIR)/$(2))
$(eval OBJ_$(1)_DIR := $(OBJ_DIR)/$(2))
$(eval SRC_$(1) := $(sort $(call RECURSIVE_WILDCARD,$(SRC_$(1)_DIR),*.cpp)))
$(eval OBJ_$(1) := $(patsubst $(SRC_$(1)_DIR)/%.cpp, $(OBJ_$(1)_DIR)/%.cpp.o, $(SRC_$(1))))
# Compilation rule
$(OBJ_$(1)_DIR)/%.cpp.o: $(SRC_$(1)_DIR)/%.cpp | prebuild
	mkdir -p $$(dir $$@)
	$(CXX) $(3) $(CPP_FLAGS) $(OPTIMIZATION_FLAGS) $(ARCH_FLAGS) $(DEFINE_FLAGS) $(INCLUDE_DIRS) -MMD -MF $$@.d -c $$< -o $$@
# Dependency files
-include $(OBJ_$(1):.o=.o.d)
endef

# Dynamic creation of build rules for files in directory
define PREPARE_DEFAULT_C_COMPILE_RULE
# Source files
$(eval SRC_$(1)_DIR := $(SRC_DIR)/$(2))
$(eval OBJ_$(1)_DIR := $(OBJ_DIR)/$(2))
$(eval SRC_$(1) := $(wildcard $(SRC_$(1)_DIR)/*.c))
$(eval OBJ_$(1) := $(patsubst $(SRC_$(1)_DIR)/%.c, $(OBJ_$(1)_DIR)/%.c.o, $(SRC_$(1))))
# Compilation rule
$(OBJ_$(1)_DIR)/%.c.o: $(SRC_$(1)_DIR)/%.c | prebuild
	mkdir -p $(OBJ_$(1)_DIR)
	$(CC) $(3) $(C_FLAGS) $(OPTIMIZATION_FLAGS) $(ARCH_FLAGS) $(DEFINE_FLAGS) $(INCLUDE_DIRS) -MMD -MF $$@.d -c $$< -o $$@
# Dependency files
-include $(OBJ_$(1):.o=.o.d)
endef

# Dynamic creation of lib build rules
define DEFAULT_LIB_COMPILE_RULE =
$(OBJ_$(1)_DIR)/%.cpp.o: $(3RD_PARTY_$(1)_DIR)/%.cpp
	@mkdir -p $(OBJ_$(1)_DIR)
	$(CXX) $(CPP_FLAGS) $(OPTIMIZATION_FLAGS) $(DEFINE_FLAGS) $(INCLUDE_DIRS) -MMD -MF $$@.d -c $$< -o $$@
endef

# Dynamic creation of build rules for files in lib directory
define PREPARE_DEFAULT_LIBCPP_COMPILE_RULE
# Source files
$(eval 3RD_PARTY_$(1)_DIR := $(3RD_PARTY_DIR)/$(2))                              
$(eval OBJ_$(1)_DIR := $(OBJ_DIR)/$(2))                              
$(eval 3RD_PARTY_$(1) := $(wildcard $(3RD_PARTY_$(1)_DIR)/*.cpp))         
$(eval OBJ_$(1) := $(patsubst $(3RD_PARTY_$(1)_DIR)/%.cpp, $(OBJ_$(1)_DIR)/%.cpp.o, $(3RD_PARTY_$(1)))) 
# Compilation rule
$(OBJ_$(1)_DIR)/%.cpp.o: $(3RD_PARTY_$(1)_DIR)/%.cpp
	mkdir -p $(OBJ_$(1)_DIR)
	$(CXX) $(3) $(CPP_FLAGS) $(OPTIMIZATION_FLAGS) $(ARCH_FLAGS) $(DEFINE_FLAGS) $(INCLUDE_DIRS) -MMD -MF $$@.d -c $$< -o $$@
# Dependency files
-include $(OBJ_$(1):.o=.o.d)
endef

# Dynamic creation of build rules for files in lib directory
define PREPARE_DEFAULT_LIBC_COMPILE_RULE
# Source files
$(eval 3RD_PARTY_$(1)_DIR := $(3RD_PARTY_DIR)/$(2))                              
$(eval OBJ_$(1)_DIR := $(OBJ_DIR)/$(2))                              
$(eval 3RD_PARTY_$(1) := $(wildcard $(3RD_PARTY_$(1)_DIR)/*.c))
$(eval OBJ_$(1) := $(patsubst $(3RD_PARTY_$(1)_DIR)/%.c, $(OBJ_$(1)_DIR)/%.c.o, $(3RD_PARTY_$(1)))) 
# Compilation rule
$(OBJ_$(1)_DIR)/%.c.o: $(3RD_PARTY_$(1)_DIR)/%.c
	mkdir -p $(OBJ_$(1)_DIR)
	$(CC) $(3) $(CPP_FLAGS) $(OPTIMIZATION_FLAGS) $(ARCH_FLAGS) $(DEFINE_FLAGS) $(INCLUDE_DIRS) -MMD -MF $$@.d -c $$< -o $$@
# Dependency files
-include $(OBJ_$(1):.o=.o.d)
endef

# Check compiler version
define CHECK_COMPILER_VERSION
	$(info *** Checking compiler version ***)
	$(eval COMPILER_DESC:=$(shell command -v $(CXX) >/dev/null 2>&1 && basename $(CXX) | sed 's/-.*//' || echo ""))

	$(if $(COMPILER_DESC),,\
		$(error Compiler does not exist) \
	)

	$(eval COMPILER_VERSION_FULL:=$(shell $(CXX) --version | sed -n '1s/^[^0-9]*\([0-9\.]*\).*$$/\1/p'))
	$(eval COMPILER_VERSION_MAJOR:=$(firstword $(subst ., ,$(COMPILER_VERSION_FULL))))

	$(eval COMPILER_DESC:=$(subst em++,EMCC,$(COMPILER_DESC)))
	$(eval COMPILER_DESC:=$(subst g++,GCC,$(COMPILER_DESC)))
	$(eval COMPILER_DESC:=$(subst clang,CLANG,$(COMPILER_DESC)))

	$(info Compiler: $(COMPILER_DESC))
	$(info Version: $(COMPILER_VERSION_MAJOR))

	$(if $(or $(COMPILER_VERSION_$(COMPILER_DESC)_$(OS_ARCH_TYPE)_MIN),$(COMPILER_VERSION_$(COMPILER_DESC)_$(OS_ARCH_TYPE)_MAX)),\
		,\
		$(error Compiler not supported) \
	)

	$(if $(COMPILER_VERSION_$(COMPILER_DESC)_$(OS_ARCH_TYPE)_MIN), \
		$(if $(filter 1,$(call LESS_THAN,$(COMPILER_VERSION_MAJOR),$(COMPILER_VERSION_$(COMPILER_DESC)_$(OS_ARCH_TYPE)_MIN))), \
			$(error Too low compiler version), \
			$(if $(COMPILER_VERSION_$(COMPILER_DESC)_$(OS_ARCH_TYPE)_MAX), \
				$(if $(filter 1,$(call GREATER_THAN,$(COMPILER_VERSION_MAJOR),$(COMPILER_VERSION_$(COMPILER_DESC)_$(OS_ARCH_TYPE)_MAX))), \
					$(error Too high compiler version) \
				), \
			) 
		), \
	)
endef

# Link-time optimization (called by SET_FLAGS): make LTO=true ... compiles and links with -flto
# (-flto=auto for GCC: parallel LTRANS jobs). The optimization flags are also passed to the linker, because
# with LTO the code is optimized again at link time. Libraries built by cmake (zlib-ng, libdeflate, hwloc, ...)
# are linked as before (without LTO). After switching LTO on/off run make clean.
define SET_LTO
	$(if $(filter true,$(LTO)), \
		$(eval LTO_FLAGS:=$(if $(filter wasm32,$(ARCH_TYPE)),-flto,-flto=auto)) \
		$(eval C_FLAGS+=$(LTO_FLAGS)) \
		$(eval CPP_FLAGS+=$(LTO_FLAGS)) \
		$(eval LINKER_FLAGS+=$(LTO_FLAGS) $(if $(filter wasm32,$(ARCH_TYPE)),,$(OPTIMIZATION_FLAGS))) \
		$(info *** Link-time optimization: $(LTO_FLAGS) ***) \
	)
endef

# Linker (called by SET_FLAGS): make LD=<linker> ... links with -fuse-ld=<linker>, e.g. LD=mold (fast, multithreaded),
# LD=lld, LD=gold, LD=bfd; LD=ld or no LD: the default linker of the compiler (GNU ld on Linux).
# Only LD given on the make command line is used: make itself defines LD=ld, and LD in the environment is often
# the full path of a toolchain's ld (e.g. conda), not a name for -fuse-ld.
define SET_LINKER
	$(if $(findstring command line,$(origin LD)), \
		$(if $(filter-out ld,$(LD)), \
			$(if $(shell (command -v ld.$(LD) || command -v $(LD)) >/dev/null 2>&1 && echo found),, \
				$(error Linker '$(LD)' (neither ld.$(LD) nor $(LD)) is not installed or not in PATH)) \
			$(eval LINKER_FLAGS+=-fuse-ld=$(LD)) \
			$(info *** Linking with $(LD) ***) \
		) \
	)
endef

# Add type-specifix flags
define SET_FLAGS
	$(if $(filter Linux_x86_64,$(OS_ARCH_TYPE)), \
		$(eval PLATFORM_SPECIFIC_C_FLAGS:=) \
		$(eval PLATFORM_SPECIFIC_CPP_FLAGS:=) \
		$(eval PLATFORM_SPECIFIC_LINKER_FLAGS:=-fabi-version=6), \
		$(if $(filter Linux_aarch64,$(OS_ARCH_TYPE)), \
			$(eval PLATFORM_SPECIFIC_C_FLAGS:=) \
			$(eval PLATFORM_SPECIFIC_CPP_FLAGS:=-ffp-contract=off) \
			$(eval PLATFORM_SPECIFIC_LINKER_FLAGS:=-fabi-version=6), \
			$(if $(filter Darwin_arm64,$(OS_ARCH_TYPE)), \
				$(eval PLATFORM_SPECIFIC_C_FLAGS:=) \
				$(eval PLATFORM_SPECIFIC_CPP_FLAGS:=-ffp-contract=off) \
				$(eval PLATFORM_SPECIFIC_LINKER_FLAGS:=), \
				$(if $(filter Darwin_x86_64,$(OS_ARCH_TYPE)), \
					$(eval PLATFORM_SPECIFIC_C_FLAGS:=) \
					$(eval PLATFORM_SPECIFIC_CPP_FLAGS:=) \
					$(eval PLATFORM_SPECIFIC_LINKER_FLAGS:=) \
				) \
			) \
		) \
	)

	$(if $(filter wasm32,$(ARCH_TYPE)), \
		$(eval C_FLAGS+=-std=$(C_STD) -Wall -fPIC -pthread -fpermissive $(PLATFORM_SPECIFIC_C_FLAGS)) \
		$(eval CPP_FLAGS+=-std=$(CPP_STD) -Wall -fPIC -pthread -fpermissive $(PLATFORM_SPECIFIC_CPP_FLAGS)) \
		$(eval LINKER_FLAGS+=-lm $(PLATFORM_SPECIFIC_LINKER_FLAGS)), \
		$(eval C_FLAGS+=-std=$(C_STD) -Wall -fPIC -pthread -fpermissive $(PLATFORM_SPECIFIC_C_FLAGS)) \
		$(eval CPP_FLAGS+=-std=$(CPP_STD) -Wall -fPIC -pthread -fpermissive $(PLATFORM_SPECIFIC_CPP_FLAGS)) \
		$(eval LINKER_FLAGS+=-lm -lpthread $(PLATFORM_SPECIFIC_LINKER_FLAGS) $(STATIC_LFLAGS)) \
	)
	$(call SET_LINKER)
	$(eval PY_FLAGS:=-Wl,-undefined,dynamic_lookup -shared)


	$(if $(filter release,$(1)), \
		$(eval OPTIMIZATION_FLAGS+=-O3) \
		$(eval C_FLAGS+=) \
		$(eval CPP_FLAGS+= ), \
		$(if $(filter debug,$(1)), \
			$(eval OPTIMIZATION_FLAGS+=-O0 -g) \
			$(eval C_FLAGS+=) \
			$(eval CPP_FLAGS+= ) \
			$(if $(filter wasm32,$(ARCH_TYPE)), \
				$(eval WASM_LINK_FLAGS+=-gsource-map --source-map-base /) \
			), \
			$(if $(filter ASan,$(1)), \
				$(eval OPTIMIZATION_FLAGS+=-O3 -g) \
				$(eval C_FLAGS+=-fsanitize=address) \
				$(eval CPP_FLAGS+=-fsanitize=address) \
				$(eval LINKER_FLAGS+=-fsanitize=address), \
				$(if $(filter TSan,$(1)), \
					$(eval OPTIMIZATION_FLAGS+=-O3 -g) \
					$(eval C_FLAGS+=-fsanitize=thread) \
					$(eval CPP_FLAGS+=-fsanitize=thread) \
					$(eval LINKER_FLAGS+=-fsanitize=thread -static-libgcc -static-libstdc++), \
					$(if $(filter UBSan,$(1)), \
						$(eval OPTIMIZATION_FLAGS+=-O3 -g) \
						$(eval C_FLAGS+=-fsanitize=undefined) \
						$(eval CPP_FLAGS+=-fsanitize=undefined) \
						$(eval LINKER_FLAGS+=-fsanitize=undefined), \
						$(if $(filter LSan,$(1)), \
							$(eval OPTIMIZATION_FLAGS+=-O3 -g) \
							$(eval C_FLAGS+=-fsanitize=leak) \
							$(eval CPP_FLAGS+=-fsanitize=leak) \
							$(eval LINKER_FLAGS+=-fsanitize=leak), \
							$(if $(filter MSan,$(1)), \
								$(eval OPTIMIZATION_FLAGS+=-O3 -g) \
								$(eval C_FLAGS+=-fsanitize=memory) \
								$(eval CPP_FLAGS+=-fsanitize=memory) \
								$(eval LINKER_FLAGS+=-fsanitize=memory), \
							) \
						) \
					) \
				) \
			) \
		) \
	)

	# em++ optimizes the final .wasm (binaryen/wasm-opt) and the JS glue only with -O at link time
	$(if $(filter wasm32,$(ARCH_TYPE)),$(eval LINKER_FLAGS+=$(OPTIMIZATION_FLAGS)))
	$(call SET_LTO)

	$(eval CPP_FLAGS_SSE2:=$(CPP_FLAGS) -msse2)
	$(eval CPP_FLAGS_SSE4:=$(CPP_FLAGS) -msse4)
	$(eval CPP_FLAGS_AVX:=$(CPP_FLAGS) -mavx)
	$(eval CPP_FLAGS_AVX2:=$(CPP_FLAGS) -mavx2)
	$(eval CPP_FLAGS_AVX512:=$(CPP_FLAGS) -mavx512f -mavx512dq)
	$(eval CPP_FLAGS_NEON:=$(CPP_FLAGS))

	$(eval INCLUDE_DIRS+=$(REFRESH_DIR))
	$(info Prebuild jobs: $(PREBUILD_JOBS))
prebuild: 
	$(PREBUILD_JOBS)
endef

### Macros checking system and software
# Check for NASM
define CHECK_NASM
	$(eval NASM_VERSION:=$(shell $(NASM) --version 2>/dev/null))
endef

# Choose lib for gzip decompression
define CHOOSE_GZIP_DECOMPRESSION
	$(if $(filter wasm32,$(ARCH_TYPE)), \
		$(info *** WebAssembly: skipping gzip decompression library ***) \
		$(eval GZ_TARGET:=none), \
		$(if $(filter x86_64,$(ARCH_TYPE)), \
	    	$(if $(and $(NASM_VERSION),$(ISAL_DIR)), \
				$(eval GZ_TARGET:=isa-l) \
				$(eval PREBUILD_JOBS+=isa-l) \
				$(eval INCLUDE_DIRS+=-I$(ISAL_DIR)/include) ,\
				$(eval GZ_TARGET:=zlib-ng) \
				$(eval PREBUILD_JOBS+=zlib-ng) \
				$(eval INCLUDE_DIRS+=-I$(ZLIB_DIR)/build-g++ -I$(ZLIB_DIR)/build-g++/zlib-ng) \
			), \
			$(eval GZ_TARGET:=zlib-ng) \
			$(eval PREBUILD_JOBS+=zlib-ng) \
			$(eval INCLUDE_DIRS+=-I$(ZLIB_DIR)/build-g++ -I$(ZLIB_DIR)/build-g++/zlib-ng) \
	  	) \
	)

	$(if $(filter isa-l,$(GZ_TARGET)), \
		$(info ISAL will be used for gzip decompression) \
		$(eval GZ_LIB:=isa-l.a) \
		$(eval LIBRARY_FILES+=$(ISAL_A)) \
		$(eval LINKER_DIRS+=-L $(ISAL_A_DIR))
		$(eval C_FLAGS+=-DREFRESH_USE_IGZIP) \
		$(eval CPP_FLAGS+=-DREFRESH_USE_IGZIP), \
		$(if $(filter none,$(GZ_TARGET)), \
			$(info No gzip decompression library for WebAssembly), \
			$(info zlib-ng will be used for gzip decompression) \
			$(eval GZ_LIB:=libz-ng.a) \
			$(eval LIBRARY_FILES+=$(ZLIB_A)) \
			$(eval LINKER_DIRS+=-L $(ZLIB_A_DIR))
			$(eval C_FLAGS+=-DREFRESH_USE_ZLIB) \
			$(eval CPP_FLAGS+=-DREFRESH_USE_ZLIB) \
		) \
	)
endef

# Check for OS and architecture
define CHECK_OS_ARCH
	$(if $(MSVC), \
		$(eval OS_TYPE:=windows) \
		$(eval ARCH_TYPE:=x86_64), \
		$(eval OS_TYPE:=$(shell uname -s 2>/dev/null || echo not)) \
		$(eval ARCH_TYPE:=$(shell uname -m 2>/dev/null || echo not)) \
		)

	$(eval OS_ARCH_TYPE:=$(OS_TYPE)_$(ARCH_TYPE))

	$(eval CPU_EXTENSIONS_DEFS:=)

	$(if $(filter Darwin,$(OS_TYPE)), \
		$(if $(shell sysctl -n machdep.cpu.features machdep.cpu.leaf7_features 2>/dev/null | tr ' ' '\n' | grep -qi '^avx$$' && echo yes),  $(eval CPU_EXTENSIONS_DEFS+=-DSIMD_AVX),) \
		$(if $(shell sysctl -n machdep.cpu.features machdep.cpu.leaf7_features 2>/dev/null | tr ' ' '\n' | grep -qi '^avx2$$' && echo yes), $(eval CPU_EXTENSIONS_DEFS+=-DSIMD_AVX2),) \
		$(if $(shell sysctl -n machdep.cpu.features machdep.cpu.leaf7_features 2>/dev/null | tr ' ' '\n' | grep -qi 'avx512' && echo yes),   $(eval CPU_EXTENSIONS_DEFS+=-DSIMD_AVX512),) \
		$(if $(filter arm64,$(ARCH_TYPE)),$(eval CPU_EXTENSIONS_DEFS+=-DSIMD_NEON),) \
	, \
		$(if $(shell grep -q 'avx' /proc/cpuinfo && echo yes),   $(eval CPU_EXTENSIONS_DEFS+=-DSIMD_AVX),) \
		$(if $(shell grep -q 'avx2' /proc/cpuinfo && echo yes),  $(eval CPU_EXTENSIONS_DEFS+=-DSIMD_AVX2),) \
		$(if $(shell grep -q 'avx512' /proc/cpuinfo && echo yes),$(eval CPU_EXTENSIONS_DEFS+=-DSIMD_AVX512),) \
		$(if $(shell grep -q 'neon' /proc/cpuinfo && echo yes),  $(eval CPU_EXTENSIONS_DEFS+=-DSIMD_NEON),) \
	)

	$(if $(filter wasm wasm_node,$(1)), \
		$(eval ARCH_FLAGS:=-DARCH_WASM) \
		$(eval ARCH_TYPE:=wasm32) \
		$(eval OS_ARCH_TYPE:=wasm32) \
		$(eval CXX:=em++) \
		$(eval CC:=emcc) \
		$(eval AR:=emar) \
		$(eval CMAKE_CMD:=emcmake cmake) \
		$(eval ARCH_FLAGS+=-DSIMD_WASM -msimd128) \
		$(if $(filter wasm_node,$(1)), \
			$(eval WASM_TARGET:=node) \
			$(eval WASM_LINK_FLAGS:=-s WASM=1 -s ENVIRONMENT=node -s NODERAWFS=1 -s INITIAL_MEMORY=512MB -s MAXIMUM_MEMORY=4GB -s ALLOW_MEMORY_GROWTH=1 -s EXIT_RUNTIME=1 -pthread -s USE_PTHREADS=1 -s PTHREAD_POOL_SIZE=2*navigator.hardwareConcurrency+1 -s PROXY_TO_PTHREAD=1 -s TOTAL_STACK=8MB -s DEFAULT_PTHREAD_STACK_SIZE=8MB -s DISABLE_EXCEPTION_CATCHING=0) \
			$(info *** WebAssembly (Node.js) - scalar build ***), \
			$(eval WASM_TARGET:=browser) \
			$(eval WASM_LINK_FLAGS:=-s WASM=1 -s INITIAL_MEMORY=512MB -s MAXIMUM_MEMORY=4GB -s ALLOW_MEMORY_GROWTH=1 -s EXPORTED_RUNTIME_METHODS=callMain$(COMMA)FS -s INVOKE_RUN=0 -s NO_EXIT_RUNTIME=1 -s FORCE_FILESYSTEM=1 -s USE_PTHREADS=1 -s PTHREAD_POOL_SIZE=2*navigator.hardwareConcurrency+1 -s PROXY_TO_PTHREAD=1 -s MODULARIZE=1 -s EXPORT_NAME=createFAMSA -s TOTAL_STACK=8MB -s DEFAULT_PTHREAD_STACK_SIZE=8MB -s DISABLE_EXCEPTION_CATCHING=0) \
			$(info *** WebAssembly - scalar build ***) \
		), \
		$(if $(filter arm8,$(1)), \
			$(eval ARCH_FLAGS:=-march=armv8-a -DARCH_ARM) \
			$(info *** ARMv8 with NEON extensions ***), \
			$(if $(filter m1,$(1)), \
				$(eval ARCH_FLAGS:=-march=armv8.4-a -DARCH_ARM -DSIMD_NEON) \
				$(info *** Apple M1 (or newer) with NEON extensions ***), \
				$(if $(filter sse2,$(1)), \
					$(eval ARCH_FLAGS:=-msse2 -m64 -DARCH_X64 -DSIMD_SSE2) \
					$(info *** x86-64 with SSE2 extensions ***), \
					$(if $(filter avx,$(1)), \
						$(eval ARCH_FLAGS:=-mavx -m64 -DARCH_X64 -DSIMD_AVX) \
						$(info *** x86-64 with AVX extensions ***), \
						$(if $(filter avx2,$(1)), \
							$(eval ARCH_FLAGS:=-mavx2 -m64 -DARCH_X64 -DSIMD_AVX2) \
							$(info *** x86-64 with AVX2 extensions ***), \
							$(if $(filter avx512,$(1)), \
								$(eval ARCH_FLAGS:=-mavx512f -mavx512dq -m64 -DARCH_X64 -DSIMD_AVX512) \
								$(info *** x86-64 with AVX512 extensions ***), \
								$(if $(filter generic,$(1)), \
									$(if $(filter x86_64,$(ARCH_TYPE)), \
										$(eval ARCH_FLAGS:=-DARCH_X64) \
										$(info *** Unspecified platform - using generic compilation for x86_64 ***), \
										$(eval ARCH_FLAGS:=-DARCH_ARM) \
										$(info *** Unspecified platform - using generic compilation for ARM ***)), \
									$(if $(filter native,$(1)), \
										$(if $(filter x86_64,$(ARCH_TYPE)), \
											$(eval ARCH_FLAGS:=-march=native -DARCH_X64) \
											$(eval ARCH_FLAGS+=$(CPU_EXTENSIONS_DEFS)) \
											$(info *** Native compilation for x86_64 ***), \
											$(eval ARCH_FLAGS:=-march=native -DARCH_ARM -DSIMD_NEON) \
											$(eval ARCH_FLAGS+=$(CPU_EXTENSIONS_DEFS)) \
											$(info *** Native compilation for ARM ***)), \
										$(if $(filter Darwin,$(OS_TYPE)), \
											$(if $(filter x86_64,$(ARCH_TYPE)), \
												$(eval ARCH_FLAGS:=-mavx -m64 -DARCH_X64 -DSIMD_AVX) \
												$(info *** Unspecified platform - macOS (Intel) detected, using AVX ***), \
												$(eval ARCH_FLAGS:=-march=armv8.4-a -DARCH_ARM -DSIMD_NEON) \
												$(info *** Unspecified platform - macOS (Apple Silicon) detected, using ARMv8.4-a with NEON ***)), \
											$(if $(filter x86_64,$(ARCH_TYPE)), \
												$(eval ARCH_FLAGS:=-mavx -m64 -DARCH_X64 -DSIMD_AVX) \
												$(info *** Unspecified platform - x86-64 detected, using AVX ***), \
												$(eval ARCH_FLAGS:=-march=armv8-a -DARCH_ARM) \
												$(info *** Unspecified platform - ARM detected, using ARMv8-a ***))))))))))))
	
	$(if $(filter Darwin,$(OS_TYPE)), \
		$(eval SDK_PATH:=$(shell $(CXX) -v 2>&1 | grep -- '--with-sysroot' | sed -E 's/.*--with-sysroot=([^ ]+).*/\1/')) \
		$(eval CMAKE_OSX_FIX:=-DCMAKE_OSX_SYSROOT=$(SDK_PATH)) \
	)

	$(if $(filter Darwin,$(OS_TYPE)), \
		$(eval AR_OPT:=-rcs) \
		$(eval PY_AGC_API_CFLAGS:=-Wl,-undefined,dynamic_lookup -fPIC -Wall -shared -std=c++14 -O3), \
		$(eval AR_OPT:=rcs -o) \
		$(eval PY_AGC_API_CFLAGS:=-fPIC -Wall -shared -std=c++14 -O3) \
	)
endef

# Load submodules if necessary
#	$(eval dummy:=$(shell git submodule update --init --recursive))

# INIT_SUBMODULES_FAST updates the submodules if some are not initialized (also nested ones, e.g. the Highway submodule of
# RADULS after a non-recursive "git submodule update") or were cloned but never checked out: an interrupted
# "git submodule update" (e.g. a private repository that could not be cloned) leaves the submodules cloned before with an
# empty working tree, and a later update sees the right commit and does nothing. Those have no tracked files, so checking
# them out cannot lose any work.
define INIT_SUBMODULES_FAST
	$(info *** Initialization of submodules (fast) ***)
	$(if $(and $(if $(filter true,$(CHECK_SUBMODULES)),,yes),$(shell test -f $(SUBMODULES_STAMP) && ! test .gitmodules -nt $(SUBMODULES_STAMP) && echo yes)), \
		$(info Submodules checked earlier ($(SUBMODULES_STAMP) is newer than .gitmodules), skipping; make CHECK_SUBMODULES=true checks them again), \
		$(call INIT_SUBMODULES_FAST_CHECK) \
	)
endef

# The check itself (see INIT_SUBMODULES_FAST); SUBMODULES_STAMP is created when all submodules are initialized
define INIT_SUBMODULES_FAST_CHECK
	$(eval NOT_CHECKED_OUT_SUBMODULES:=$(shell $(GIT) submodule foreach --quiet --recursive 'test -n "$$(git ls-files | head -n 1)" || echo $$displaypath' | tr -d '\r'))
	$(if $(NOT_CHECKED_OUT_SUBMODULES), \
		$(info Checking out submodules that were cloned but not checked out: $(NOT_CHECKED_OUT_SUBMODULES)) \
		$(eval dummy:=$(shell $(GIT) submodule foreach --quiet --recursive 'test -n "$$(git ls-files | head -n 1)" || git checkout -q -f HEAD')))
	$(if $(or $(NOT_CHECKED_OUT_SUBMODULES),$(shell $(GIT) submodule status --recursive | grep '^-')), \
		$(info Initializing and updating submodules...) \
		$(eval dummy:=$(shell $(GIT) submodule update --init --recursive --jobs=8)) \
		$(if $(shell $(GIT) submodule status --recursive | grep '^-'),,$(call TOUCH_SUBMODULES_STAMP)), \
		$(info Submodules are already up-to-date or none exist.) \
		$(call TOUCH_SUBMODULES_STAMP) \
	)
endef

define TOUCH_SUBMODULES_STAMP
	$(eval dummy:=$(shell mkdir -p $(dir $(SUBMODULES_STAMP)) && touch $(SUBMODULES_STAMP)))
endef

define INIT_SUBMODULES
	$(info *** Initialization of submodules ***)
	$(eval dummy:=$(shell $(GIT) submodule update --init --recursive --jobs=8))
endef

### Clean library targets
clean-zlib-ng:
	-cd $(ZLIB_DIR) && $(MAKE) -f Makefile.in clean && rm -rf build-g++

clean-isa-l:
	-cd $(ISAL_DIR) && $(MAKE) -f Makefile.unx clean

clean-libdeflate:
	-cd $(LIBDEFLATE_DIR) && rm -rf $(LIBDEFLATE_BUILD_DIR)

clean-libzstd:
	-cd $(LIBZSTD_DIR) && $(MAKE) clean

clean-raduls-inplace:
	-cd $(RADULS_INPLACE_DIR) && $(MAKE) clean

clean-raduls:
	-cd $(RADULS_DIR) && $(MAKE) clean

clean-agc:
	-cd $(AGC_DIR) && $(MAKE) clean

clean-igraph:
	-rm -rf $(IGRAPH_DIR)/build

clean-hwloc:
	-rm -rf $(HWLOC_DIR)/build

clean-mimalloc_obj:
	-rm $(MIMALLOC_OBJ)

clean-onetbb:
	-rm $(TBB_DIR)/build_gcc
	-rm $(TBB_DIR)/install_gcc

clean-cdflib_obj:
	-rm $(CDFLIB_OBJ)

clean-refresh_parallel_queues_monitor_obj:
	-rm $(CDFLIB_OBJ)

clean-sbwt:
	-rm $(SBWT_A)
	-rm $(SBWT_SDSL_A)
	-rm $(SBWT_KMC_CORE_A)
	-rm $(SBWT_KMC_TOOLS_A)
	-rm -rf $(SBWT_A_DIR)

### Testing
define show_var
	$(info $(1): $($(1)))
endef

define show_var_opt
	$(if $(1), \
		$(info $(1): $($(1))) \
	)
endef

_testing:
	$(info *** General ***)
	$(call show_var,OS_TYPE)
	$(call show_var,ARCH_TYPE)
	$(call show_var,OS_ARCH_TYPE)
	$(call show_var,ARCH_FLAGS)
	$(call show_var,NASM_VERSION)

	$(info *** Compilers ***)
	$(call show_var,COMPILER_DESC)
	$(call show_var,COMPILER_VERSION_FULL)
	$(call show_var,COMPILER_VERSION_MAJOR)
	$(call show_var,COMPILER_ALLOWED)
	$(foreach desc,\
		$(wordlist 1,$(words $(COMPILER_ALLOWED)),$(COMPILER_ALLOWED)), \
		$(call show_var,$(desc)_MIN) \
		$(call show_var,$(desc)_MAX) \
		)

	$(info *** Main directories ***)
	$(call show_var,INCLUDE_DIRS)
	$(call show_var,LIBRARY_DIRS)

	$(info *** Compiler and linker flags ***)
	$(call show_var,C_STD)
	$(call show_var,CPP_STD)
	$(call show_var,C_FLAGS)
	$(call show_var,CPP_FLAGS)
	$(call show_var,OPTIMIZATION_FLAGS)
	$(call show_var,DEFINE_FLAGS)
	$(call show_var,LINKER_FLAGS)
	$(call show_var,STATIC_LFLAGS)
	$(call show_var,CPP_FLAGS_SSE2)
	$(call show_var,CPP_FLAGS_SSE4)
	$(call show_var,CPP_FLAGS_AVX)
	$(call show_var,CPP_FLAGS_AVX2)
	$(call show_var,CPP_FLAGS_AVX512)
	$(call show_var,CPP_FLAGS_NEON)

	$(info *** Files ***)
	$(call show_var,SRC_DIR)
	$(call show_var,OBJ_DIR)
	$(call show_var,OUT_BIN_DIR)
	$(call show_var,FILES_DEFINED)
	$(foreach item,\
		$(wordlist 1,$(words $(FILES_DEFINED)),$(FILES_DEFINED)), \
		$(call show_var,SRC_$(item)_DIR) \
		$(call show_var,OBJ_$(item)_DIR) \
		$(call show_var,SRC_$(item)) \
		$(call show_var,OBJ_$(item)) \
		)

	$(info *** Libraries ***)
	$(info * gzip decompression *)
	$(call show_var,GZ_TARGET)

	$(info * zlib-ng *)
	$(call show_var_opt,ZLIB_DIR)
	$(call show_var_opt,ZLIB_A_DIR)
	$(call show_var_opt,ZLIB_A)

	$(info * isa-l *)
	$(call show_var_opt,ISAL_DIR)
	$(call show_var_opt,ISAL_A_DIR)
	$(call show_var_opt,ISAL_A)

	$(info * libdeflate *)
	$(call show_var_opt,LIBDEFLATE_DIR)
	$(call show_var_opt,LIBDEFLATE_A_DIR)
	$(call show_var_opt,LIBDEFLATE_A)
	
	$(info * libzstd *)
	$(call show_var_opt,LIBZSTD_DIR)
	$(call show_var_opt,LIBZSTD_A_DIR)
	$(call show_var_opt,LIBZSTD_A)

	$(info * mimalloc *)
	$(call show_var_opt,MIMALLOC_INCLUDE_DIR)
	$(call show_var_opt,MIMALLOC_DIR)
	$(call show_var_opt,MIMALLOC_OBJ)

	$(info * raduls *)
	$(call show_var_opt,RADULS_DIR)
	$(call show_var_opt,RADULS_A)
	$(call show_var_opt,RADULS_INPLACE_DIR)
	$(call show_var_opt,RADULS_INPLACE_A_DIR)
	$(call show_var_opt,RADULS_INPLACE_A)

	$(info * igraph *)
	$(call show_var_opt,IGRAPH_DIR)
	$(call show_var_opt,IGRAPH_A_DIR)
	$(call show_var_opt,IGRAPH_A)
	
	$(info * agc *)
	$(call show_var_opt,AGC_DIR)
	$(call show_var_opt,LIBAGC_A_DIR)
	$(call show_var_opt,LIBAGC_A)
	
	$(info * hwloc *)
	$(call show_var_opt,HWLOC_DIR)
	$(call show_var_opt,HWLOC_A_DIR)
	$(call show_var_opt,HWLOC_A)
	
	$(info * SBWT *)
	$(call show_var_opt,SBWT_DIR)
	$(call show_var_opt,SBWT_A_DIR)
	$(call show_var_opt,SBWT_A)
	$(call show_var_opt,SBWT_SDSL_A)
	$(call show_var_opt,SBWT_KMC_CORE_A)
	$(call show_var_opt,SBWT_KMC_TOOLS_A)

### COMMENTS / EXPLANATIONS
# * -ffp-contract=off - used on ARM architecture, because in SPLASH in some cases we had different results on ARM,
#                       probably exactly the same as here: https://bugs.mysql.com/bug.php?id=82760

##############################
