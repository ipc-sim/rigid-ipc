if(TARGET tinyxml2::tinyxml2)
    return()
endif()

message(STATUS "Third-party: creating target 'tinyxml2::tinyxml2'")

include(CPM)
CPMAddPackage(
    URI "gh:leethomason/tinyxml2#9.0.0"
    GIT_SHALLOW TRUE
)

add_library(tinyxml2::tinyxml2 ALIAS tinyxml2)
