#include <climits>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>

#include "summary_metadata.h"

int main(int argc, char **argv) {
  if (argc != 2) {
    return 2;
  }

  chromap::SummaryMetadata summary;
  summary.UpdateNonWhitelistCount(chromap::SUMMARY_METADATA_TOTAL, INT_MAX);
  summary.UpdateNonWhitelistCount(chromap::SUMMARY_METADATA_TOTAL, 2);
  summary.UpdateNonWhitelistCount(chromap::SUMMARY_METADATA_MAPPED, 1);
  summary.Output(argv[1], true, {}, false);

  std::ifstream report(argv[1]);
  std::string header;
  std::string row;
  std::getline(report, header);
  std::getline(report, row);
  const std::string expected =
      "non-whitelist,2147483649,0,2147483648,0,0,0.00000,0.00000";
  if (row != expected) {
    std::cerr << "Expected " << expected << ", got " << row << '\n';
    return 1;
  }
}
