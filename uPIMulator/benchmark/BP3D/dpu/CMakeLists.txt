SET(BL 10)

get_filename_component(PKG_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/../../../.." ABSOLUTE)
set(CMAKE_C_COMPILER "${PKG_ROOT}/qec_pim_package/sdk/bin/dpu-upmem-dpurte-clang")
set(CMAKE_C_FLAGS "-w -I${CMAKE_CURRENT_SOURCE_DIR}/../support -O2 -S -DNR_TASKLETS=${NR_TASKLETS} -DBL=${BL}")

file(GLOB_RECURSE SRCS *.c)

add_executable(BP3D_device ${SRCS})
