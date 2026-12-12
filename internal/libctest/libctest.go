//go:build cgo

// Package libctest calls the platform's C library, for tests that check the
// port's own C-compatible code (printf's %g, regcomp/regexec) against the libc
// samtools itself uses on the same platform. Only tests import it.
package libctest

/*
#include <regex.h>
#include <stdio.h>
#include <stdlib.h>

static int fmt_g(char *buf, int n, double d) { return snprintf(buf, n, "%g", d); }

// 0: compiled and *matched set; otherwise regcomp's error code.
static int ere(const char *pat, const char *subj, int *matched) {
	regex_t r;
	int rc = regcomp(&r, pat, REG_EXTENDED | REG_NOSUB);
	if (rc != 0) return rc;
	*matched = regexec(&r, subj, 0, NULL, 0) == 0;
	regfree(&r);
	return 0;
}
*/
import "C"

import "unsafe"

// G is printf("%g", d).
func G(d float64) string {
	var buf [64]C.char
	n := C.fmt_g(&buf[0], C.int(len(buf)), C.double(d))
	return C.GoStringN(&buf[0], n)
}

// ERE is regcomp(REG_EXTENDED|REG_NOSUB) of pat and regexec on subj: "E" when
// regcomp fails, "1" on a match, "0" otherwise. Neither may contain a NUL.
func ERE(pat, subj []byte) string {
	cp, cs := C.CString(string(pat)), C.CString(string(subj))
	defer C.free(unsafe.Pointer(cp))
	defer C.free(unsafe.Pointer(cs))
	var m C.int
	if C.ere(cp, cs, &m) != 0 {
		return "E"
	}
	if m != 0 {
		return "1"
	}
	return "0"
}
