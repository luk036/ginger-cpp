set_languages("c++20")
set_version("1.1.11")

-- Termux/Android: xmake may resolve system fmt/spdlog/abseil whose include
-- dir is $PREFIX/include. Added as `-isystem`, that dir shadows libc++'s
-- C wrappers (<string.h>, <math.h>, ...). Treat external package headers as
-- normal `-I` so the compiler keeps its own libc++ search order.
if os.getenv("PREFIX") then
    set_policy("package.include_external_headers", false)
end

-- MSVC has no gcov runtime, so only add the coverage mode where it can work.
if is_plat("windows") then
    add_rules("mode.debug", "mode.release")
else
    add_rules("mode.debug", "mode.release", "mode.coverage")
end

add_requires("doctest", "fmt", "nanobench", "spdlog")
add_requires("cxxopts", {optional = true})

-- ---------------------------------------------------------------------------
-- Options (mirror the CMake configuration)
-- ---------------------------------------------------------------------------
option("tests")
    set_default(true)
    set_showmenu(true)
    set_description("Build the doctest suite")

option("benchmarks")
    set_default(false)
    set_showmenu(true)
    set_description("Build the nanobench micro-benchmarks")

option("standalone")
    set_default(true)
    set_showmenu(true)
    set_description("Build the standalone example")

option("native")
    set_default(false)
    set_showmenu(true)
    set_description("Tune release builds for the host CPU")

if is_mode("coverage") and is_plat("windows") then
    print("warning: coverage mode requires GCC/Clang (gcov); MSVC builds will not be instrumented")
end

add_includedirs("include")

if is_plat("linux", "macosx") then
    add_syslinks("pthread")
end

-- The *_atomic root-finders use 16-byte std::atomic, so GCC/Clang emit
-- __atomic_load_16/__atomic_store_16 calls. Those live in libatomic on Linux
-- (macOS provides them via compiler-rt, MSVC has its own runtime).
if is_plat("linux") then
    add_syslinks("atomic")
end

if is_plat("linux") then
    set_warnings("all", "error")
    -- Termux/Android ships its libc++ headers under $PREFIX
    local prefix = os.getenv("PREFIX")
    if prefix then
        add_cxflags("-Wno-unused-command-line-argument", {force = true})
        add_sysincludedirs(prefix .. "/include/c++/v1", {public = true})
    end
    -- host-native tuning is opt-in so that artifacts stay portable
    if is_mode("release") and has_config("native") then
        add_cxflags("-march=native", "-mtune=native", "-ffast-math", {force = true})
    end
elseif is_plat("macosx") then
    if is_mode("release") and has_config("native") then
        add_cxflags("-march=native", "-mtune=native", "-ffast-math", {force = true})
    end
elseif is_plat("windows") then
    add_cxflags("/EHsc /utf-8 /W4 /WX /wd4702", {force = true})
    add_ldflags("/FORCE:MULTIPLE", {force = true})
    if is_mode("release") and has_config("native") then
        add_cxflags("/arch:AVX2", "/fp:fast", {force = true})
    end
end

-- ---------------------------------------------------------------------------
-- Library target
-- ---------------------------------------------------------------------------
target("Ginger")
    set_kind("static")
    -- aberth.hpp publicly includes <lds/lds.hpp>, so the Lds include dir must be public
    add_includedirs("$(projectdir)/../lds-cpp/include", {public = true})
    add_files("source/*.cpp")
    add_packages("fmt", "spdlog")
    -- The *_atomic TUs use 16-byte std::atomic, so GCC emits calls into
    -- libatomic. Propagate the link to every consumer (CMake does the same).
    if is_plat("linux") then
        add_syslinks("atomic", {public = true})
    end
    -- Match CMake's spdlog configuration so the spdlog/fmt symbol
    -- registries do not diverge between the library and its consumers.
    add_defines("SPDLOG_FMT_EXTERNAL", {public = true})
    add_headerfiles("include/(ginger/**.hpp)")
    add_includedirs("include", {public = true})
    add_rules("utils.install.cmake_importfiles")

-- rapidcheck is optionally provided by a CMake build
function add_optional_rapidcheck()
    local rapidcheck_dir = path.join(os.projectdir(), "build", "_deps", "rapidcheck-src")
    local rapidcheck_lib_dir = path.join(os.projectdir(), "build", "_deps", "rapidcheck-build")
    local rapidcheck_lib = nil

    if is_plat("windows") then
        rapidcheck_lib_dir = path.join(rapidcheck_lib_dir, "Release")
        rapidcheck_lib = path.join(rapidcheck_lib_dir, "rapidcheck.lib")
    else
        rapidcheck_lib = path.join(rapidcheck_lib_dir, "librapidcheck.a")
    end

    if os.isdir(rapidcheck_dir) and os.isfile(rapidcheck_lib) then
        add_includedirs(path.join(rapidcheck_dir, "include"))
        add_linkdirs(rapidcheck_lib_dir)
        add_links("rapidcheck")
        add_defines("RAPIDCHECK_H")
    end
end

-- ---------------------------------------------------------------------------
-- Tests
-- ---------------------------------------------------------------------------
if has_config("tests") then
    target("test_ginger")
        set_kind("binary")
        add_deps("Ginger")
        add_files("test/source/*.cpp")
        add_packages("doctest", "fmt", "spdlog")
        add_tests("default")
        add_optional_rapidcheck()
end

-- ---------------------------------------------------------------------------
-- Benchmarks: one target per bench/*.cpp, matching the CMake glob
-- ---------------------------------------------------------------------------
if has_config("benchmarks") then
    target("test_fir")
        set_kind("binary")
        add_deps("Ginger")
        add_files("bench/BM_fir.cpp")
        add_packages("nanobench", "fmt", "spdlog")

    target("test_autocorr")
        set_kind("binary")
        add_deps("Ginger")
        add_files("bench/BM_autocorr.cpp")
        add_packages("nanobench", "fmt", "spdlog")

    target("test_aberth")
        set_kind("binary")
        add_deps("Ginger")
        add_files("bench/BM_aberth.cpp")
        add_packages("nanobench", "fmt", "spdlog")

    target("test_atomic")
        set_kind("binary")
        add_deps("Ginger")
        add_files("bench/BM_atomic.cpp")
        add_packages("nanobench", "fmt", "spdlog")

    target("test_scaling")
        set_kind("binary")
        add_deps("Ginger")
        add_files("bench/BM_scaling.cpp")
        add_packages("fmt", "spdlog")
end

-- ---------------------------------------------------------------------------
-- Standalone executable
-- ---------------------------------------------------------------------------
if has_config("standalone") then
    target("GingerStandalone")
        set_kind("binary")
        add_deps("Ginger")
        add_files("standalone/source/*.cpp")
        add_packages("cxxopts", "fmt", "spdlog")
        -- set_basename keeps the platform extension (.exe on Windows)
        set_basename("Ginger")
        -- CMake's packageProject() generates <ns>/version.h; mirror it for xmake builds.
        on_load(function (target)
            local ver_inc = path.join(target:autogendir(), "include")
            local ver_hdr = path.join(ver_inc, "ginger", "version.h")
            if not os.isfile(ver_hdr) then
                os.mkdir(path.directory(ver_hdr))
                io.writefile(ver_hdr, "#pragma once\n\n" ..
                    "#define GINGER_VERSION \"1.1.11\"\n\n" ..
                    "#define GINGER_VERSION_MAJOR 1\n" ..
                    "#define GINGER_VERSION_MINOR 1\n" ..
                    "#define GINGER_VERSION_PATCH 11\n" ..
                    "#define GINGER_VERSION_TWEAK 0\n")
            end
            target:add("includedirs", ver_inc)
        end)
end
