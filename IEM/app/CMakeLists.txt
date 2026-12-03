add_executable(IEM main.cpp)

target_link_libraries(IEM PRIVATE sim)

find_package(argparse CONFIG REQUIRED)
target_link_libraries(IEM PRIVATE argparse::argparse)

find_package(HDF5 REQUIRED COMPONENTS C CXX)
target_link_libraries(IEM PRIVATE HDF5::HDF5)

find_package(spdlog CONFIG REQUIRED)
target_link_libraries(IEM PRIVATE spdlog::spdlog)

find_package(fmt CONFIG REQUIRED)
target_link_libraries(IEM PRIVATE fmt::fmt)

# Require C++20-compatible compilation for this target
target_compile_features(IEM PRIVATE cxx_std_23)

if(MSVC)
    target_compile_options(IEM PRIVATE /W4 /permissive-)
else()
    target_compile_options(IEM PRIVATE
        -Wall -Wextra -Wpedantic
    )
    if (ENABLE_SAN)
        message("Enabling ASAN and UBSAN")
        target_compile_options(IEM PRIVATE
            -fsanitize=address,undefined
            -fno-omit-frame-pointer
            -g
        )
    else()
        message("Not enabling any SANs")
    endif()
endif()

if (ENABLE_SAN)
    target_link_options(IEM PRIVATE
        -fsanitize=address,undefined
    )
endif()