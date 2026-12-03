add_library(logger
    H5DatasetLogger.cpp
    H5VarLogger.cpp
    # Logging Policies
        policies/TriggerPolicy.cpp
        policies/PeriodicPolicy.cpp
)

target_compile_features(logger PUBLIC cxx_std_23)

target_include_directories(logger PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_include_directories(logger PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/policies)
#target_include_directories(logger PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../sim)

find_package(HDF5 REQUIRED COMPONENTS C CXX)
target_link_libraries(logger PRIVATE HDF5::HDF5)

find_package(Boost REQUIRED)
target_link_libraries(logger PRIVATE Boost::boost)

find_package(spdlog CONFIG REQUIRED)
target_link_libraries(logger PRIVATE spdlog::spdlog)

find_package(reflectcpp CONFIG REQUIRED)
target_link_libraries(logger PRIVATE reflectcpp::reflectcpp)

find_package(fmt CONFIG REQUIRED)
target_link_libraries(logger PRIVATE fmt::fmt)

if (ENABLE_SAN)
    target_compile_options(logger PRIVATE
        -fsanitize=address,undefined
        -fno-omit-frame-pointer
        -g
    )
endif()

target_link_libraries(logger PRIVATE sim)
