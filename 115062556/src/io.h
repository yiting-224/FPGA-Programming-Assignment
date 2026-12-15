// Reading the test case file and writing the assignment.
#pragma once

#include <string>
#include <vector>

#include "hypergraph.h"

// Parses the input file. Returns false (and fills err) on a malformed file.
bool readInput(const char* path, Hypergraph& H, Topology& T, std::string& err);

// Writes one FPGA id per line.
bool writeOutput(const char* path, const std::vector<int>& part);
