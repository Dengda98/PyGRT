BUILD_DIR := build
INC_DIR := include
SRC_DIR := src
BIN_DIR := bin
LIB_DIR := lib
LNAME := grt
LIBS_NAME := lib$(LNAME).a
LIBD_NAME := lib$(LNAME).so

VERSION := v$(shell cat version )
DATE := $(shell date +%Y-%m-%d)


# 在Github构建时，仅编译出静态库，这样 -lfftw3 类似的表述既能用于Github构建也能在本地链接动态库时构建

# link options for FFTW
# NEED EXPLICITY SET LIBRARY PATH on MacOS
LFFTW_FLAGS := -lfftw3 -lfftw3f

CC := gcc

# add -static to enforce gcc link the static library, no matter standard-lib or custom-lib,
# -l like "-l:libXYZ.a" should be saved for conditional compile.
FOMPFLAGS := -fopenmp 

# NetCDF library
LNETCDF_FLAGS :=  -lnetcdf

# LibYAML
LYAML_FLAGS := -lyaml

# link static library on Windows
LINK_STATIC := 

# expand stack memory for Windows
STACK_MEM := 

ifeq ($(OS),Windows_NT)  # link static oenpmp on windows
	STACK_MEM := -Wl,-stack,0x1000000
    LINK_STATIC := -static
endif

LDFLAGS := $(LINK_STATIC) $(FOMPFLAGS) -lm $(LFFTW_FLAGS) $(LNETCDF_FLAGS) $(LYAML_FLAGS) $(STACK_MEM)

# change architecture for macOS, from make command
ARCH = 

# load args from command
CFLAGS2 := 

# However, Maybe -static is not working for standard-lib on MacOS, 
# at least for now, it's not a big problem.
CFLAGS := -O3 -std=gnu99 \
		  -fPIC -Wall -Wextra -I$(shell realpath $(INC_DIR)) $(CFLAGS2) \
		  -DGRT_VERSION=\"$(VERSION)\" -DGRT_DATE=\"$(DATE)\" -D_GNU_SOURCE  $(ARCH)  $(FOMPFLAGS)
#  -fdump-tree-all  -g -ffast-math -O3 -fno-associative-math  -march=native -mtune=native 
#  -Wconversion -Wsign-conversion -Wfloat-conversion -Wcast-qual -Wcast-align


SRCS := $(shell find $(SRC_DIR) -type f -name '*.c')
OBJS := $(patsubst $(SRC_DIR)/%.c,$(BUILD_DIR)/%.o,$(SRCS))
DEPS := $(OBJS:.o=.d)
PROGS := $(BIN_DIR)/grt
LIBS := $(LIB_DIR)/$(LIBS_NAME) $(LIB_DIR)/$(LIBD_NAME)

.PHONY: all objs progs libs clean cleanbuild
.DELETE_ON_ERROR:

all: progs libs
objs: $(OBJS)
progs: $(PROGS)
libs: $(LIBS)

# 将配置模板按原文嵌入 gcap，生成文件只保存在构建目录
GCAP_BUILD := $(BUILD_DIR)/tools/gcap
$(GCAP_BUILD)/grt_gcap.o: CFLAGS += -iquote $(GCAP_BUILD)
$(GCAP_BUILD)/grt_gcap.o: $(GCAP_BUILD)/config.yaml.inc

$(GCAP_BUILD)/config.yaml.inc: $(SRC_DIR)/tools/gcap/config.yaml Makefile
	@mkdir -p $(@D)
	od -An -v -tu1 $< | awk '{ for (i = 1; i <= NF; ++i) printf "%s,", $$i; print "" }' > $@

# 编译时同时生成头文件依赖，-MP 允许移动或移除旧头文件
$(BUILD_DIR)/%.o: $(SRC_DIR)/%.c Makefile
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) -MMD -MP -c $< -o $@

-include $(DEPS)

$(sort $(BIN_DIR) $(LIB_DIR)):
	@mkdir -p $@

$(PROGS): $(OBJS) | $(BIN_DIR)
	$(CC) -o $@ $(OBJS) $(LDFLAGS)

$(LIB_DIR)/$(LIBD_NAME): $(OBJS) | $(LIB_DIR)
	$(CC) -shared -o $@ $(OBJS) $(LDFLAGS)

# 重新创建静态库，避免残留已删除的目标文件
$(LIB_DIR)/$(LIBS_NAME): $(OBJS) | $(LIB_DIR)
	@rm -f $@
	$(AR) rcs $@ $(OBJS)

cleanbuild:
	rm -rf $(BUILD_DIR)

clean: cleanbuild
	rm -rf $(LIB_DIR)
	rm -rf $(BIN_DIR)
