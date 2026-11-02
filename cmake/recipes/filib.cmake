if(TARGET filib::filib)
    return()
endif()

message(STATUS "Third-party: creating target 'filib::filib'")

include(CPM)
CPMAddPackage("gh:txstc55/filib#31c801fc45b545a7809911b193498efdb4bd930d")

add_library(filib::filib ALIAS filib)