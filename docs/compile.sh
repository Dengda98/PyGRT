#!/bin/bash

set -euo pipefail

# 编译 PyGRT，优先使用本次编译的可执行文件
(
    cd ../pygrt/C_extension
    make clean
    make -j
)
grt_source_dir="$(realpath ../pygrt/C_extension/bin)"
export PATH="${grt_source_dir}:${PATH}"
grt -h

# 两种语言共用同一份示例结果和 API 文档
(
    cd source
    bash run_all.sh
)

make clean
bash create_api_rst.sh
doxygen doxyfile_h
