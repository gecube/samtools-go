package hts

import (
	"bufio"
	"bytes"
	"errors"
	"os"
)

// ReadSAMHeaderFile reads the header of a plain-text SAM file
// (sam_hdr_create / sam_hdr_build_from_sam_file): the leading lines that
// start with '@'.
func ReadSAMHeaderFile(path string) (*Header, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	br := bufio.NewReaderSize(f, 1<<16)
	var text bytes.Buffer
	for {
		c, err := br.Peek(1)
		if err != nil || c[0] != '@' {
			break
		}
		line, err := br.ReadBytes('\n')
		line = bytes.TrimSuffix(line, []byte("\n"))
		line = bytes.TrimSuffix(line, []byte("\r"))
		if len(line) < 3 || !isAlpha(line[1]) || !isAlpha(line[2]) {
			Errorf("sam_hrecs_error] Header line does not have a two character key")
			return nil, errors.New("bad header")
		}
		if len(line) == 3 && string(line) == "@CO" {
			line = append(line, '\t')
		}
		if len(line) < 4 || !validHeaderType(line) {
			Errorf("sam_hdr_build_from_sam_file] Invalid header line: must start with @HD/@SQ/@RG/@PG/@CO")
			return nil, errors.New("bad header")
		}
		text.Write(line)
		text.WriteByte('\n')
		if err != nil {
			break
		}
	}
	h := &Header{Text: text.Bytes()}
	if err := h.FillHrecs(); err != nil {
		return nil, err
	}
	return h, nil
}

func validHeaderType(s []byte) bool {
	switch string(s[1:3]) {
	case "HD", "SQ", "RG", "PG":
		return s[3] == '\t'
	case "CO":
		return true
	}
	return false
}

// ReadHeaderFile reads the header of a BAM or plain SAM file (sam_open +
// sam_hdr_read).
func ReadHeaderFile(path string) (*Header, error) {
	in, err := Open(path, 1)
	if err != nil {
		return nil, err
	}
	defer in.Close()
	switch in.Format {
	case FormatBAM:
		return in.ReadHeader()
	case FormatSAM:
		if in.Compression != NoCompression {
			return nil, errors.New("compressed SAM is not supported by this port")
		}
		return ReadSAMHeaderFile(path)
	}
	return nil, errors.New("not a SAM or BAM file")
}
