if(TARGET simple_bvh::simple_bvh)
    return()
endif()

message(STATUS "Third-party: creating target 'simple_bvh::simple_bvh'")

include(CPM)
CPMAddPackage("gh:ipc-sim/SimpleBVH#6d4b162cc87f156cf9a538a447ef17b94233d60c")