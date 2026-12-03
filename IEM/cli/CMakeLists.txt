add_executable(iem-dump-chkpt iem-dump-chkpt.cpp)

find_package(argparse CONFIG REQUIRED)
find_package(HDF5 REQUIRED COMPONENTS C CXX)
find_package(spdlog CONFIG REQUIRED)
find_package(fmt CONFIG REQUIRED)

target_link_libraries(iem-dump-chkpt PRIVATE sim)
target_link_libraries(iem-dump-chkpt PRIVATE argparse::argparse HDF5::HDF5 spdlog::spdlog fmt::fmt)
