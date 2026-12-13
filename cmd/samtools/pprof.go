//go:build pprof

package main

// Built with -tags pprof, SAMTOOLS_CPUPROFILE=FILE writes a CPU profile and SAMTOOLS_MEMPROFILE=FILE an allocation
// profile (for harness/bench.py work; the default build has neither).

import (
	"os"
	"runtime"
	"runtime/pprof"
)

func init() {
	if path := os.Getenv("SAMTOOLS_CPUPROFILE"); path != "" {
		f, err := os.Create(path)
		if err == nil && pprof.StartCPUProfile(f) == nil {
			atExit = append(atExit, func() { pprof.StopCPUProfile(); f.Close() })
		}
	}
	if path := os.Getenv("SAMTOOLS_MEMPROFILE"); path != "" {
		runtime.MemProfileRate = 64 << 10
		atExit = append(atExit, func() {
			if f, err := os.Create(path); err == nil {
				pprof.Lookup("allocs").WriteTo(f, 0)
				f.Close()
			}
		})
	}
}
