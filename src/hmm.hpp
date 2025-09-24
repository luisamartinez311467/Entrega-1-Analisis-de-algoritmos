#pragma once
#include <vector>
#include <string>
#include <stdexcept>
#include <limits>
#include <cmath>
#include <algorithm>

class HMM {
public:
  HMM();

  void set_pi(double pi_H, double pi_L);
  void set_A(double a_HH, double a_HL, double a_LH, double a_LL);
  void set_B(double AH,double CH,double GH,double TH,
             double AL,double CL,double GL,double TL);

  double evaluar(const std::string& seq);
  std::string reconocer(const std::string& seq);

private:
  int sym_index(char c) const;
  std::vector<int> encode(const std::string& seq) const;

  double forward_log(const std::vector<int>& obs) const;
  std::string viterbi_path(const std::vector<int>& obs) const;

  std::vector<double> pi_, log_pi_;
  std::vector<std::vector<double>> A_, log_A_;
  std::vector<std::vector<double>> B_, log_B_;

  static double logsumexp(const std::vector<double>& v);
  static double safe_log(double x);
};
