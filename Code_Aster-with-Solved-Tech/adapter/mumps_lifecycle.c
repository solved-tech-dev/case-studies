// SPDX-License-Identifier: GPL-3.0-or-later
#define _GNU_SOURCE
#include <dlfcn.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

typedef void (*dmumps_function)(void *);

void ca_call_real_dmumps(intptr_t address)
{
    static dmumps_function original;
    static void *original_library;
    if (!original) {
        const char *library_path = getenv("CA_REAL_DMUMPS");
        if (!library_path || !*library_path) {
            fprintf(stderr, "[CA_MUMPS_SHIM_ERROR] CA_REAL_DMUMPS is unset\n");
            abort();
        }
        dlerror();
        original_library = dlopen(library_path, RTLD_NOW | RTLD_LOCAL);
        const char *message = dlerror();
        if (message || !original_library) {
            fprintf(stderr, "[CA_MUMPS_SHIM_ERROR] dlopen %s: %s\n",
                    library_path, message ? message : "failed");
            abort();
        }
        dlerror();
        original = (dmumps_function)dlsym(original_library, "dmumps_");
        message = dlerror();
        if (message || !original) {
            fprintf(stderr, "[CA_MUMPS_SHIM_ERROR] dlsym dmumps_: %s\n",
                    message ? message : "not found");
            abort();
        }
    }
    original((void *)address);
}
