cmake_minimum_required(VERSION 3.20)
project(ASC_ode)

set (CMAKE_CXX_STANDARD 20)


include_directories(src nanoblas/src)

add_subdirectory (nanoblas)

add_subdirectory (mechsystem)

add_executable (test_ode demos/test_ode.cpp)
target_link_libraries (test_ode PUBLIC nanoblas)

add_executable (demo_autodiff demos/demo_autodiff.cpp)
target_link_libraries (demo_autodiff PUBLIC nanoblas)

add_executable (convergence_study demos/convergence.cpp)
target_link_libraries (convergence_study PUBLIC nanoblas)

add_executable (test_rc demos/test_rc.cpp)
target_link_libraries (test_rc PUBLIC nanoblas)

add_executable(stepsizecontrol_demo demos/demo_stepsizecontrol.cpp)
target_link_libraries (stepsizecontrol_demo PUBLIC nanoblas)

add_executable(demo_arenstorforbit demos/arenstorforbit.cpp)
target_link_libraries (demo_arenstorforbit PUBLIC nanoblas)

add_executable(demo_oregonator demos/oregonator.cpp)
target_link_libraries (demo_oregonator PUBLIC nanoblas)

add_executable(demo_pendulum demos/pendulum.cpp)
target_link_libraries(demo_pendulum PUBLIC nanoblas)

add_executable(demo_stoermerverlet demos/stoermerverlet_massspring.cpp)
target_link_libraries(demo_stoermerverlet PUBLIC nanoblas)

add_executable(demo_dae demos/dae.cpp)
target_link_libraries(demo_dae PUBLIC nanoblas)

enable_testing()
add_subdirectory (tests)

