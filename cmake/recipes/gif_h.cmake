if(TARGET gif_h::gif_h)
    return()
endif()

message(STATUS "Third-party: creating target 'gif_h::gif_h'")

include(CPM)
CPMAddPackage(
    URI "gh:charlietangora/gif-h#3d2657b9ad40aac9fd6f75ad079335856e94d664"
    DOWNLOAD_ONLY YES
)

add_library(gif_h INTERFACE)
target_include_directories(gif_h INTERFACE ${gif-h_SOURCE_DIR})
add_library(gif_h::gif_h ALIAS gif_h)
