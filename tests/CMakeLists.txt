include(FetchContent)

FetchContent_Declare(
  Catch2
  GIT_REPOSITORY https://github.com/catchorg/Catch2.git
  GIT_TAG        v3.4.0
)
FetchContent_MakeAvailable(Catch2)

add_executable (test_convergence test_convergence.cpp)
target_include_directories (test_convergence PRIVATE ../demos)
target_link_libraries (test_convergence PRIVATE nanoblas Catch2::Catch2WithMain)

add_test (NAME convergence COMMAND test_convergence)