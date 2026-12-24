/**
 * @file   grt.h
 * @author Zhu Dengda (zhudengda@mail.iggcas.ac.cn)
 * @date   2025-08
 * 
 * 集合所有相关的头文件
 * 
 */

#pragma once

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <sys/stat.h>
#include <dirent.h>
#include <ctype.h>
#include <stdbool.h>

#include "grt/common/RT_matrix.h"
#include "grt/common/attenuation.h"
#include "grt/common/bessel.h"
#include "grt/common/checkerror.h"
#include "grt/common/colorstr.h"
#include "grt/common/const.h"
#include "grt/common/coord.h"
#include "grt/common/finite_fault.h"
#include "grt/common/logo.h"
#include "grt/common/matrix.h"
#include "grt/common/model.h"
#include "grt/common/myfftw.h"
#include "grt/common/mynetcdf.h"
#include "grt/common/progressbar.h"
#include "grt/common/radiation.h"
#include "grt/common/rcv_point.h"
#include "grt/common/sacio.h"
#include "grt/common/search.h"
#include "grt/common/src_point.h"
#include "grt/common/tensor.h"
#include "grt/common/travt.h"
#include "grt/common/util.h"
#include "grt/common/version.h"


#include "grt/dynamic/dygrnlib.h"
#include "grt/dynamic/syn_output.h"
#include "grt/dynamic/grnspec.h"
#include "grt/dynamic/signals.h"
#include "grt/dynamic/source.h"


#include "grt/modal/eigenfn.h"
#include "grt/modal/energy.h"
#include "grt/modal/modal_def.h"
#include "grt/modal/modal_util.h"
#include "grt/modal/modgrn.h"
#include "grt/modal/root.h"
#include "grt/modal/root_delta.h"
#include "grt/modal/secular.h"


#include "grt/static/stgrnlib.h"
#include "grt/static/static_layer.h"
#include "grt/static/static_source.h"
#include "grt/static/static_nc.h"


#include "grt/static/okada.h"


#include "grt/integral/iostats.h"
#include "grt/integral/k_integ.h"
#include "grt/integral/kernel.h"


#include "grt/lamb/elliptic.h"
#include "grt/lamb/lamb1.h"
#include "grt/lamb/lamb2.h"
#include "grt/lamb/lamb3.h"
#include "grt/lamb/lamb_poly.h"
#include "grt/lamb/lamb_util.h"


#ifdef WITH_BAK
    #include "grt/dynamic/bak/grn0.h"
    #include "grt/dynamic/bak/layer0.h"
    #include "grt/static/bak/static_grn0.h"
    #include "grt/integral/bak/bessel_coef.h"
    #include "grt/integral/bak/converg/converg.h"
    #include "grt/integral/bak/converg/kmax.h"
    #include "grt/integral/bak/converg/methods.h"
    #include "grt/integral/bak/converg/ptam.h"
    #include "grt/integral/bak/converg/sam.h"
    #include "grt/integral/bak/dcm0.h"
    #include "grt/integral/bak/dwm.h"
    #include "grt/integral/bak/fim.h"
    #include "grt/integral/bak/integral0.h"
    #include "grt/integral/bak/ptam_integ.h"
    #include "grt/integral/bak/quadratic.h"
    #include "grt/integral/bak/safim.h"
#else
    #include "grt/dynamic/grn.h"
    #include "grt/dynamic/layer.h"
    #include "grt/static/static_grn.h"
    #include "grt/integral/dcm.h"
    #include "grt/integral/integral.h"
#endif
