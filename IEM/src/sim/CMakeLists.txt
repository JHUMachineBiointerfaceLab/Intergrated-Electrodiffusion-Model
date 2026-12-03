add_library(sim
    dataManagement.cpp
    definitions.cpp
    expProtocols.cpp
    modelEqns.cpp
    IonChannels/MIRZ.cpp
    IonChannels/MCINTYRE.cpp
    IonChannels/MRG02.cpp
    IonChannels/TIGER.cpp
    IonChannels/BELLINGER.cpp
    IonChannels/Leak.cpp
    IonChannels/Utils.cpp
    Introspection.cpp
    Config.cpp
    ConfigUtils.cpp
)

target_compile_features(sim PUBLIC cxx_std_23)

target_include_directories(sim PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

target_link_libraries(sim PUBLIC logger stim)

find_package(cereal CONFIG REQUIRED)
target_link_libraries(sim PRIVATE cereal::cereal)

find_package(Eigen3 CONFIG REQUIRED)
target_link_libraries(sim PRIVATE Eigen3::Eigen)

find_package(HDF5 REQUIRED COMPONENTS C CXX)
target_link_libraries(sim PRIVATE HDF5::HDF5)

find_package(spdlog CONFIG REQUIRED)
target_link_libraries(sim PRIVATE spdlog::spdlog)

find_package(reflectcpp CONFIG REQUIRED)
target_link_libraries(sim PRIVATE reflectcpp::reflectcpp)

find_package(fmt CONFIG REQUIRED)
target_link_libraries(sim PRIVATE fmt::fmt)

if(MINGW)
    target_compile_options(sim PRIVATE
            $<$<COMPILE_LANGUAGE:CXX>:-Wa,-mbig-obj>
    )
    set_source_files_properties(
            Config.cpp
            PROPERTIES COMPILE_OPTIONS "-g0"
    )
endif()

if (ENABLE_SAN)
    target_compile_options(sim PRIVATE
        -fsanitize=address,undefined
        -fno-omit-frame-pointer
        -g
    )
endif()
