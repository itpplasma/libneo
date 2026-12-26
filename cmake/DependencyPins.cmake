# fpm.toml owns the dependency revisions for every build entrypoint.
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_LIST_DIR}/../fpm.toml")
file(STRINGS "${CMAKE_CURRENT_LIST_DIR}/../fpm.toml" _libneo_dependencies
    REGEX "^(fortio|fortstd|fortnum|fortfem) = ")
foreach(_libneo_dependency IN ITEMS fortio fortstd fortnum fortfem)
    set(_libneo_found OFF)
    foreach(_libneo_line IN LISTS _libneo_dependencies)
        if(_libneo_line MATCHES "^${_libneo_dependency} = ")
            string(REGEX MATCH "rev = \"([0-9a-f]+)\"" _libneo_match
                "${_libneo_line}")
            set(_libneo_revision "${CMAKE_MATCH_1}")
            string(LENGTH "${_libneo_revision}" _libneo_length)
            if(NOT _libneo_length EQUAL 40)
                message(FATAL_ERROR "Invalid ${_libneo_dependency} revision in fpm.toml")
            endif()
            string(TOUPPER "${_libneo_dependency}" _libneo_upper)
            set(LIBNEO_${_libneo_upper}_REF "${_libneo_revision}")
            set(_libneo_found ON)
        endif()
    endforeach()
    if(NOT _libneo_found)
        message(FATAL_ERROR "Missing ${_libneo_dependency} revision in fpm.toml")
    endif()
endforeach()

# Fortio adds FortStd with compile options of its own. The first declaration
# wins, so this revision replaces the one in Fortio.
include(FetchContent)
FetchContent_Declare(fortstd
    GIT_REPOSITORY https://github.com/lazy-fortran/fortstd.git
    GIT_TAG ${LIBNEO_FORTSTD_REF})
