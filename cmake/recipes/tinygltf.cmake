if(TARGET tinygltf::tinygltf)
    return()
endif()

message(STATUS "Third-party: creating target 'tinygltf::tinygltf'")

include(CPM)
CPMAddPackage(
    URI "gh:syoyo/tinygltf@2.5.0"
    DOWNLOAD_ONLY YES
)

add_library(tinygltf INTERFACE)
target_include_directories(tinygltf INTERFACE ${tinygltf_SOURCE_DIR})
add_library(tinygltf::tinygltf ALIAS tinygltf)
