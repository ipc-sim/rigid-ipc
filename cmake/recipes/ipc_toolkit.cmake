if(TARGET ipc::toolkit)
    return()
endif()

message(STATUS "Third-party: creating target 'ipc::toolkit'")

include(CPM)
CPMAddPackage("gh:ipc-sim/ipc-toolkit#d41d6ca93cf9b9c4c01a3177fbb68b63c6b74df1")