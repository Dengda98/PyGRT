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


# 默认使用最新版，WITH_BAK=1 整套切换到旧积分方法和垂直波函数基底
WITH_BAK ?= 0
SRCS := $(shell find $(SRC_DIR) -type d -name bak -prune -o -type f -name '*.c' -print)

ifeq ($(WITH_BAK),1)
    # bak/foo0.c 替换同模块的 foo.c，其余备份源码仅在备份版参与编译
    BAK_SRCS := $(shell find $(SRC_DIR) -type f -path '*/bak/*.c')
    REPLACED := $(subst /bak/,/,$(patsubst %0.c,%.c,$(filter %0.c,$(BAK_SRCS))))
    SRCS := $(filter-out $(REPLACED),$(SRCS)) $(BAK_SRCS)

    override CFLAGS += -DWITH_BAK
    MODE := bak
else ifeq ($(WITH_BAK),0)
    MODE := default
else
    $(error WITH_BAK must be 0 or 1)
endif

OBJ_DIR := $(BUILD_DIR)/$(MODE)

OBJS := $(patsubst $(SRC_DIR)/%.c,$(OBJ_DIR)/%.o,$(SRCS))
DEPS := $(OBJS:.o=.d)
PROGS := $(BIN_DIR)/grt
LIBS := $(LIB_DIR)/$(LIBS_NAME) $(LIB_DIR)/$(LIBD_NAME)

.PHONY: all objs progs libs clean cleanbuild
.DELETE_ON_ERROR:

all: progs libs
objs: $(OBJS)
progs: $(PROGS)
libs: $(LIBS)

# 各输出文件独立依赖当前版本的链接标记，缺少标记时重新链接
$(PROGS): $(BIN_DIR)/%: $(OBJ_DIR)/.linked-%
$(LIBS):  $(LIB_DIR)/%: $(OBJ_DIR)/.linked-%
$(OBJ_DIR)/.linked-%: ;

# 链接成功后只保留当前版本的标记，时间戳与输出文件一致
UPDATE_MODE = rm -f $(BUILD_DIR)/*/.linked-$(@F) && touch -r $@ $(OBJ_DIR)/.linked-$(@F)

# 编译时同时生成头文件依赖，-MP 允许移动或移除旧头文件
$(OBJ_DIR)/%.o: $(SRC_DIR)/%.c Makefile
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) -MMD -MP -c $< -o $@

-include $(DEPS)

$(sort $(BIN_DIR) $(LIB_DIR)):
	@mkdir -p $@

$(PROGS): $(OBJS) | $(BIN_DIR)
	$(CC) -o $@ $(OBJS) $(LDFLAGS)
	@$(UPDATE_MODE)

$(LIB_DIR)/$(LIBD_NAME): $(OBJS) | $(LIB_DIR)
	$(CC) -shared -o $@ $(OBJS) $(LDFLAGS)
	@$(UPDATE_MODE)

# ar 只更新列出的成员，切换版本时需重建归档，避免残留上次的实现
$(LIB_DIR)/$(LIBS_NAME): $(OBJS) | $(LIB_DIR)
	@rm -f $@
	$(AR) rcs $@ $(OBJS)
	@$(UPDATE_MODE)

cleanbuild:
	rm -rf $(BUILD_DIR)

clean: cleanbuild
	rm -rf $(LIB_DIR)
	rm -rf $(BIN_DIR)
