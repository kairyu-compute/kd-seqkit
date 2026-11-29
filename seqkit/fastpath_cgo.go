//go:build !purego

package main

/*
#cgo darwin LDFLAGS: ${SRCDIR}/../crates/kishuseq-core/target/release/libkishuseq_core.a -lm
#cgo linux LDFLAGS: ${SRCDIR}/../crates/kishuseq-core/target/release/libkishuseq_core.a -lm -ldl -lpthread
#include <stdlib.h>

extern int kishuseq_try_fastpath(int argc, const char * const *argv);
*/
import "C"

import (
	"os"
	"unsafe"
)

const fastpathFallbackCode = -2

func tryFastpath(args []string) int {
	if os.Getenv("KISHUSEQ_FORCE_UPSTREAM") == "1" {
		return fastpathFallbackCode
	}
	if len(args) < 2 {
		return fastpathFallbackCode
	}

	argc := len(args)
	cArgs := C.malloc(C.size_t(argc) * C.size_t(unsafe.Sizeof(uintptr(0))))
	if cArgs == nil {
		return fastpathFallbackCode
	}
	defer C.free(cArgs)

	argSlice := unsafe.Slice((**C.char)(cArgs), argc)
	for i, a := range args {
		cs := C.CString(a)
		argSlice[i] = cs
	}
	defer func() {
		for _, cs := range argSlice {
			C.free(unsafe.Pointer(cs))
		}
	}()

	rc := C.kishuseq_try_fastpath(C.int(argc), (**C.char)(cArgs))
	return int(rc)
}
