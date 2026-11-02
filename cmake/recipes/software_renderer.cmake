if(TARGET software_renderer::software_renderer)
    return()
endif()

message(STATUS "Third-party: creating target 'software_renderer::software_renderer'")

include(CPM)
CPMAddPackage("gh:zfergus/software-renderer#2453b2b05b42e95ff38d1b6f91c9857390087a69")