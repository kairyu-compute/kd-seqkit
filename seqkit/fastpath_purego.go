//go:build purego

package main

const fastpathFallbackCode = -2

func tryFastpath(_ []string) int {
	return fastpathFallbackCode
}
