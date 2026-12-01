// Copyright (C) 2018 Chun Shen

#include "Util.h"

#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

namespace StringUtility {

vector<string> parse_a_line(string line, string delimiter, string ignore) {
    string trimed_line = line;
    if (ignore.length() != 0) {
        trimed_line = line.substr(0, line.find(ignore));
    }
    return (parse_a_line(trimed_line, delimiter));
}

vector<string> parse_a_line(string line, string delimiter) {
    string word;
    vector<string> word_list;
    size_t pos = 0;
    while ((pos = line.find(delimiter)) != string::npos) {
        word = line.substr(0, pos);
        if (word.length() > 0) {
            word_list.push_back(word);
        }
        line.erase(0, pos + delimiter.length());
    }
    if (line.length() != 0) {
        word_list.push_back(line);
    }
    return (word_list);
}

string get_valence_quark_table_name(string nucleon, int A, double Q2) {
    std::ostringstream Q2_label;
    Q2_label << std::setprecision(10) << Q2;
    string name = "tables/" + nucleon + "_valence_quark_samples";
    if (A == 197) {
        name += "_NPDFAu";
    } else if (A == 208) {
        name += "_NPDFPb";
    }
    if (Q2_label.str() != "1") name += "_Q2_" + Q2_label.str();
    return (name + ".dat");
}

}  // namespace StringUtility
