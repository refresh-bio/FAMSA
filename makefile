all: famsa

# *** REFRESH makefile utils
include refresh.mk

$(call INIT_SUBMODULES_FAST)
$(call INIT_GLOBALS)
$(call CHECK_OS_ARCH, $(PLATFORM))

# *** Project directories
$(call SET_SRC_OBJ_BIN,src,obj,bin)
3RD_PARTY_DIR := ./3rd_party

# *** Project configuration
$(call ADD_MIMALLOC, $(3RD_PARTY_DIR)/mimalloc)
$(call PROPOSE_ZLIB_NG, $(3RD_PARTY_DIR)/zlib-ng)
$(call PROPOSE_ISAL, $(3RD_PARTY_DIR)/isa-l)
$(call CHOOSE_GZIP_DECOMPRESSION)
$(call ADD_LIBDEFLATE, $(3RD_PARTY_DIR)/libdeflate)
$(call ADD_REFRESH_LIB, $(3RD_PARTY_DIR))
ifneq ($(ARCH_TYPE),wasm32)
$(call ADD_HWLOC, $(3RD_PARTY_DIR)/hwloc)
endif
$(call SET_STATIC, $(STATIC_LINK))
$(call SET_C_CPP_STANDARDS, c11, c++20)
$(call SET_GIT_COMMIT)

$(call SET_FLAGS, $(TYPE))

$(call SET_COMPILER_VERSION_ALLOWED, GCC, Linux_x86_64, 11, 20)
$(call SET_COMPILER_VERSION_ALLOWED, GCC, Linux_aarch64, 11, 20)
$(call SET_COMPILER_VERSION_ALLOWED, GCC, Darwin_x86_64, 11, 13)
$(call SET_COMPILER_VERSION_ALLOWED, GCC, Darwin_arm64, 11, 13)
$(call SET_COMPILER_VERSION_ALLOWED, EMCC, wasm32, 3, 99)

ifneq ($(MAKECMDGOALS),clean)
$(call CHECK_COMPILER_VERSION)
endif

# *** Source files and rules
$(eval $(call PREPARE_DEFAULT_COMPILE_RULE,MAIN,))
$(eval $(call PREPARE_DEFAULT_COMPILE_RULE,CORE,core))
$(eval $(call PREPARE_DEFAULT_COMPILE_RULE,LCS,lcs))
$(eval $(call PREPARE_DEFAULT_COMPILE_RULE,TREE,tree))
$(eval $(call PREPARE_DEFAULT_COMPILE_RULE,UTILS,utils))

# *** Targets
ifeq ($(ARCH_TYPE),wasm32)
ifeq ($(WASM_TARGET),node)
# Node.js CLI build: run as `node bin/famsa_node.js [options] input output`
famsa: $(OUT_BIN_DIR)/famsa_node.js
$(OUT_BIN_DIR)/famsa_node.js: \
	$(OBJ_MAIN) $(OBJ_CORE) $(OBJ_LCS) $(OBJ_TREE) $(OBJ_UTILS)
	-mkdir -p $(OUT_BIN_DIR)
	$(CXX) -o $@ \
	$(OBJ_MAIN) $(OBJ_CORE) $(OBJ_LCS) $(OBJ_TREE) $(OBJ_UTILS) \
	$(LIBRARY_FILES) $(LINKER_FLAGS) $(LINKER_DIRS) $(WASM_LINK_FLAGS)
else
famsa: $(OUT_BIN_DIR)/famsa.js web/version.json
$(OUT_BIN_DIR)/famsa.js: \
	$(OBJ_MAIN) $(OBJ_CORE) $(OBJ_LCS) $(OBJ_TREE) $(OBJ_UTILS)
	-mkdir -p $(OUT_BIN_DIR)
	$(CXX) -o $@ \
	$(OBJ_MAIN) $(OBJ_CORE) $(OBJ_LCS) $(OBJ_TREE) $(OBJ_UTILS) \
	$(LIBRARY_FILES) $(LINKER_FLAGS) $(LINKER_DIRS) $(WASM_LINK_FLAGS)
web/version.json: src/version.h
	@VER=$$(grep 'FAMSA_VER' src/version.h | grep -o '"[^"]*"' | tr -d '"'); \
	 DATE=$$(grep 'FAMSA_DATE' src/version.h | grep -o '"[^"]*"' | tr -d '"'); \
	 GIT=$$(git describe --always --dirty 2>/dev/null || echo ""); \
	 if [ -n "$$GIT" ]; then FULL="$$VER-$$GIT ($$DATE)"; else FULL="$$VER ($$DATE)"; fi; \
	 echo "{\"version\":\"$$FULL\"}" > web/version.json; \
	 echo "Generated web/version.json: $$FULL"
endif
else
famsa: $(OUT_BIN_DIR)/famsa
$(OUT_BIN_DIR)/famsa: mimalloc_obj \
	$(OBJ_MAIN) $(OBJ_CORE) $(OBJ_LCS) $(OBJ_TREE) $(OBJ_UTILS)
	-mkdir -p $(OUT_BIN_DIR)
	$(CXX) -o $@  \
	$(MIMALLOC_OBJ) \
	$(OBJ_MAIN) $(OBJ_CORE) $(OBJ_LCS) $(OBJ_TREE) $(OBJ_UTILS) \
	$(LIBRARY_FILES) $(LINKER_FLAGS) $(LINKER_DIRS)
endif

# *** Cleaning
.PHONY: clean init
clean: clean-libdeflate clean-mimalloc_obj clean-zlib-ng clean-isa-l
	-rm -r $(OBJ_DIR)
	-rm -r $(OUT_BIN_DIR)
	-rm -r web/version.json

init:
	$(call INIT_SUBMODULES)
