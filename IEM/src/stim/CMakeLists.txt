add_library(stim
        Stimulation.cpp)

target_compile_features(stim PUBLIC cxx_std_23)

target_include_directories(stim PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_include_directories(stim PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../sim)
target_include_directories(stim PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../logger)

find_package(spdlog CONFIG REQUIRED)
target_link_libraries(stim PRIVATE spdlog::spdlog)

find_package(reflectcpp CONFIG REQUIRED)
target_link_libraries(stim PRIVATE reflectcpp::reflectcpp)

if (ENABLE_SAN)
    target_compile_options(stim PRIVATE
        -fsanitize=address,undefined
        -fno-omit-frame-pointer
        -g
    )
endif()

target_link_libraries(stim PRIVATE sim)
