# Dependencies for builds without vcpkg (CALFEM_FETCH_DEPS=ON). Each package is taken from the system when
# find_package() finds it, and otherwise downloaded with FetchContent. FetchContent_MakeAvailable() makes the
# later find_package() calls (here and in tests/) resolve to the downloaded copies. Versions match the vcpkg
# baseline in vcpkg.json. Eigen is not downloaded: it is a public dependency of calfem, so it must be installed
# (e.g. a distribution package or an environment module).

include(FetchContent)

set(_calfem_fetch_packages)

if(CALFEM_WITH_MESH)
    FetchContent_Declare(CDT
        URL https://github.com/artem-ogre/CDT/archive/refs/tags/1.4.4.tar.gz
        URL_HASH SHA256=97e57bdd1cf8219dcc81634236a502390a20dda3599dd3414a74343b7f03427f
        SOURCE_SUBDIR CDT
        FIND_PACKAGE_ARGS CONFIG)
    list(APPEND _calfem_fetch_packages CDT)
endif()

if(CALFEM_BUILD_TESTS)
    FetchContent_Declare(Catch2
        URL https://github.com/catchorg/Catch2/archive/refs/tags/v3.11.0.tar.gz
        URL_HASH SHA256=82fa1cb59dc28bab220935923f7469b997b259eb192fb9355db62da03c2a3137
        FIND_PACKAGE_ARGS 3 CONFIG)
    FetchContent_Declare(nlohmann_json
        URL https://github.com/nlohmann/json/releases/download/v3.12.0/json.tar.xz
        URL_HASH SHA256=42f6e95cad6ec532fd372391373363b62a14af6d771056dbfc86160e6dfff7aa
        FIND_PACKAGE_ARGS CONFIG)
    list(APPEND _calfem_fetch_packages Catch2 nlohmann_json)
endif()

if(_calfem_fetch_packages)
    FetchContent_MakeAvailable(${_calfem_fetch_packages})
endif()

# A downloaded Catch2 does not put its CMake modules (Catch.cmake for catch_discover_tests) on the module path
if(catch2_SOURCE_DIR)
    list(APPEND CMAKE_MODULE_PATH "${catch2_SOURCE_DIR}/extras")
endif()
