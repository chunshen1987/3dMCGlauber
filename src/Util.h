// Copyright (C) 2018 Chun Shen

#ifndef SRC_UTIL_H_
#define SRC_UTIL_H_

#include <string>
#include <vector>

using std::string;
using std::vector;

namespace StringUtility {

vector<string> parse_a_line(string line, string delimiter);
vector<string> parse_a_line(string line, string delimiter, string ignore);

//! The file with the valence quark x samples of a proton or neutron in a
//! nucleus with mass number A (nuclear PDFs are used for Au and Pb only) at the
//! scale Q2 [GeV^2]. Q2 = 1 has no label in the file name.
string get_valence_quark_table_name(string nucleon, int A, double Q2);

}  // namespace StringUtility

#endif  // SRC_UTIL_H_
