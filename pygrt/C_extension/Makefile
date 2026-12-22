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

# link static library on Windows
LINK_STATIC := 

# expand stack memory for Windows
STACK_MEM := 

ifeq ($(OS),Windows_NT)  # link static oenpmp on windows
	STACK_MEM := -Wl,-stack,0x1000000
    LINK_STATIC := -static
endif

LDFLAGS := $(LINK_STATIC) $(FOMPFLAGS) -lm $(LFFTW_FLAGS) $(LNETCDF_FLAGS) $(STACK_MEM)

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


# 默认跳过任意层级的 bak 目录，make WITH_BAK=1 同时编译并注册旧模块
WITH_BAK ?= 0
ifeq ($(WITH_BAK),1)
    override CFLAGS += -DGRT_WITH_BAK
    SRCS := $(shell find $(SRC_DIR) -type f -name '*.c')
    OBJ_DIR := $(BUILD_DIR)/with-bak
else ifeq ($(WITH_BAK),0)
    SRCS := $(shell find $(SRC_DIR) -type d -name bak -prune -o -type f -name '*.c' -print)
    OBJ_DIR := $(BUILD_DIR)/default
else
    $(error WITH_BAK must be 0 or 1)
endif

OBJS := $(patsubst $(SRC_DIR)/%.c,$(OBJ_DIR)/%.o,$(SRCS))
DEPS := $(OBJS:.o=.d)
PROGS := $(BIN_DIR)/grt
LIBS := $(LIB_DIR)/$(LIBS_NAME) $(LIB_DIR)/$(LIBD_NAME)

.PHONY: all objs progs libs clean cleanbuild FORCE
.DELETE_ON_ERROR:

all: progs libs
objs: $(OBJS)
progs: $(PROGS)
libs: $(LIBS)

# 两种模式分别缓存目标文件，切换时按各产物的实际模式重新链接
# 各产物的编译模式标记只在链接成功后更新
BAK_TARGETS := $(foreach target,$(PROGS) $(LIBS),$(if $(wildcard $(dir $(target)).$(notdir $(target))-with-bak),$(target)))
ifeq ($(WITH_BAK),1)
    RELINK := $(filter-out $(BAK_TARGETS),$(PROGS) $(LIBS))
    UPDATE_BAK_MARK = touch $(@D)/.$(@F)-with-bak
else
    RELINK := $(BAK_TARGETS)
    UPDATE_BAK_MARK = rm -f $(@D)/.$(@F)-with-bak
endif

ifneq ($(strip $(RELINK)),)
$(RELINK): FORCE
endif

# 编译时同时生成头文件依赖，-MP 允许移动或移除旧头文件
$(OBJ_DIR)/%.o: $(SRC_DIR)/%.c Makefile
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) -MMD -MP -c $< -o $@

-include $(DEPS)

$(BIN_DIR) $(LIB_DIR):
	@mkdir -p $@

$(PROGS): $(OBJS) | $(BIN_DIR)
	$(CC) -o $@ $(OBJS) $(LDFLAGS)
	@$(UPDATE_BAK_MARK)

$(LIB_DIR)/$(LIBD_NAME): $(OBJS) | $(LIB_DIR)
	$(CC) -shared -o $@ $(OBJS) $(LDFLAGS)
	@$(UPDATE_BAK_MARK)

# ar 只更新列出的成员，重建归档以免切回默认模式后残留旧模块
$(LIB_DIR)/$(LIBS_NAME): $(OBJS) | $(LIB_DIR)
	@rm -f $@
	$(AR) rcs $@ $(OBJS)
	@$(UPDATE_BAK_MARK)

cleanbuild:
	rm -rf $(BUILD_DIR)

clean: cleanbuild
	rm -rf $(LIB_DIR)
	rm -rf $(BIN_DIR)
