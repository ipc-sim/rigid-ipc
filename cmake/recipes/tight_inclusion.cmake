if(TARGET tight_inclusion::tight_inclusion)
    return()
endif()

message(STATUS "Third-party: creating target 'tight_inclusion::tight_inclusion'")

include(CPM)
CPMAddPackage("gh:Continuous-Collision-Detection/Tight-Inclusion#b913416aecf1bbb8a51726039dcb94f395849cab")

add_library(tight_inclusion::tight_inclusion ALIAS tight_inclusion)