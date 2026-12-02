# packJPG WebAssembly build (Emscripten + thin extern "C" buffer API)

EMXX      ?= em++
NODE      ?= $(shell if [ -n "$$EMSDK_NODE" ] && "$$EMSDK_NODE" -e "" >/dev/null 2>&1; then printf '%s' "$$EMSDK_NODE"; else command -v node 2>/dev/null || printf 'node'; fi)
SRC_DIR   := ../../source
BUILD_DIR := build

WASM_JS   := packjpg.js
WASM_BIN  := packjpg.wasm

CORE_SRCS := \
	$(SRC_DIR)/aricoder.cpp \
	$(SRC_DIR)/bitops.cpp \
	$(SRC_DIR)/codec_pipeline.cpp \
	$(SRC_DIR)/jpeg_codec.cpp \
	$(SRC_DIR)/pjg_codec.cpp

API_SRC   := wasm_api.cpp

OBJS := \
	$(BUILD_DIR)/aricoder.o \
	$(BUILD_DIR)/bitops.o \
	$(BUILD_DIR)/codec_pipeline.o \
	$(BUILD_DIR)/jpeg_codec.o \
	$(BUILD_DIR)/pjg_codec.o \
	$(BUILD_DIR)/wasm_api.o

DEPS := \
	$(SRC_DIR)/aricoder.h \
	$(SRC_DIR)/bitops.h \
	$(SRC_DIR)/codec_context.h \
	$(SRC_DIR)/codec_pipeline.h \
	$(SRC_DIR)/dct8x8.h \
	$(SRC_DIR)/jpeg_codec.h \
	$(SRC_DIR)/pjg_codec.h \
	$(SRC_DIR)/pjpgtbl.h \
	Makefile

EM_CXXFLAGS ?= -std=c++17 -O3 -flto -msimd128 -fwasm-exceptions \
               -funroll-loops -fomit-frame-pointer \
               -Wall -Wextra -pedantic -DPJG_MEMORY_ONLY -I$(SRC_DIR)

EXPORTED_FNS := ["_pjg_wasm_alloc","_pjg_wasm_free","_pjg_wasm_probe_magic","_pjg_wasm_convert","_pjg_wasm_last_error","_pjg_wasm_version"]
EXPORTED_RT  := ["HEAPU8","UTF8ToString"]

EM_LDFLAGS ?= -O3 -flto -msimd128 -fwasm-exceptions \
              -sFILESYSTEM=0 \
              -sALLOW_MEMORY_GROWTH=1 \
              -sINITIAL_MEMORY=16777216 \
              -sMAXIMUM_MEMORY=1073741824 \
              -sSTACK_SIZE=1048576 \
              -sMALLOC=emmalloc \
              -sMODULARIZE=1 \
              -sEXPORT_ES6=1 \
              -sEXPORT_NAME=createPackJPGModule \
              -sENVIRONMENT=web,worker,node \
              -sEXPORTED_FUNCTIONS='$(EXPORTED_FNS)' \
              -sEXPORTED_RUNTIME_METHODS='$(EXPORTED_RT)'

.PHONY: all test clean

ifneq ($(filter clean,$(MAKECMDGOALS)),)
.NOTPARALLEL:
endif

all: $(WASM_JS)

$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

$(BUILD_DIR)/%.o: $(SRC_DIR)/%.cpp $(DEPS) | $(BUILD_DIR)
	@mkdir -p $(BUILD_DIR)
	$(EMXX) $(EM_CXXFLAGS) -c $< -o $@

$(BUILD_DIR)/wasm_api.o: $(API_SRC) $(DEPS) | $(BUILD_DIR)
	@mkdir -p $(BUILD_DIR)
	$(EMXX) $(EM_CXXFLAGS) -c $< -o $@

$(WASM_JS): $(OBJS)
	$(EMXX) $(OBJS) $(EM_LDFLAGS) -o $(WASM_JS)

test: all
	$(NODE) test_wasm.mjs

clean:
	rm -rf $(BUILD_DIR) $(WASM_JS) $(WASM_BIN)
