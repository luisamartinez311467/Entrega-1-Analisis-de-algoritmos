#include "hmm.hpp"

double HMM::safe_log(double x) {
  if (x <= 0.0) return -std::numeric_limits<double>::infinity();
  return std::log(x);
}

double HMM::logsumexp(const std::vector<double>& v) {
  if (v.empty()) return -std::numeric_limits<double>::infinity();
  double m = *std::max_element(v.begin(), v.end());
  if (!std::isfinite(m)) return m;
  double s = 0.0;
  for (double x : v) s += std::exp(x - m);
  return m + std::log(s);
}

int HMM::sym_index(char c) const {
  switch (std::toupper(static_cast<unsigned char>(c))) {
    case 'A': return 0;
    case 'C': return 1;
    case 'G': return 2;
    case 'T': return 3;
    default:
      throw std::invalid_argument("Secuencia inválida (usa A,C,G,T).");
  }
}

std::vector<int> HMM::encode(const std::string& seq) const {
  if (seq.empty()) throw std::invalid_argument("La secuencia está vacía.");
  std::vector<int> v; v.reserve(seq.size());
  for (char c : seq) v.push_back(sym_index(c));
  return v;
}

HMM::HMM() {
  pi_ = {0.5, 0.5};
  A_  = {{0.5, 0.5},
         {0.4, 0.6}};
  B_  = {
          {0.2, 0.3, 0.3, 0.2}, // H
          {0.3, 0.2, 0.2, 0.3}  // L
        };

  log_pi_.resize(2);
  for (int i=0;i<2;++i) log_pi_[i] = safe_log(pi_[i]);

  log_A_.assign(2, std::vector<double>(2));
  for (int i=0;i<2;++i)
    for (int j=0;j<2;++j)
      log_A_[i][j] = safe_log(A_[i][j]);

  log_B_.assign(2, std::vector<double>(4));
  for (int s=0;s<2;++s)
    for (int k=0;k<4;++k)
      log_B_[s][k] = safe_log(B_[s][k]);
}

void HMM::set_pi(double pi_H, double pi_L) {
  if (pi_H<=0 || pi_L<=0 || std::abs((pi_H+pi_L)-1.0) > 1e-12)
    throw std::invalid_argument("pi_H + pi_L debe ser 1 y ambos > 0.");
  pi_[0]=pi_H; pi_[1]=pi_L;
  log_pi_[0]=safe_log(pi_[0]); log_pi_[1]=safe_log(pi_[1]);
}

void HMM::set_A(double a_HH, double a_HL, double a_LH, double a_LL) {
  if (a_HH<=0||a_HL<=0||std::abs((a_HH+a_HL)-1.0)>1e-12) 
    throw std::invalid_argument("Fila H de A debe sumar 1 y >0.");
  if (a_LH<=0||a_LL<=0||std::abs((a_LH+a_LL)-1.0)>1e-12)
    throw std::invalid_argument("Fila L de A debe sumar 1 y >0.");
  A_={{a_HH,a_HL},{a_LH,a_LL}};
  for (int i=0;i<2;++i) for (int j=0;j<2;++j) log_A_[i][j]=safe_log(A_[i][j]);
}

void HMM::set_B(double AH,double CH,double GH,double TH,
                double AL,double CL,double GL,double TL) {
  if (AH<=0||CH<=0||GH<=0||TH<=0||std::abs((AH+CH+GH+TH)-1.0)>1e-12)
    throw std::invalid_argument("Emisiones de H deben sumar 1 y >0.");
  if (AL<=0||CL<=0||GL<=0||TL<=0||std::abs((AL+CL+GL+TL)-1.0)>1e-12)
    throw std::invalid_argument("Emisiones de L deben sumar 1 y >0.");
  B_={{AH,CH,GH,TH},{AL,CL,GL,TL}};
  for (int s=0;s<2;++s) for (int k=0;k<4;++k) log_B_[s][k]=safe_log(B_[s][k]);
}

double HMM::forward_log(const std::vector<int>& obs) const {
  const int N = 2;
  const int T = static_cast<int>(obs.size());
  std::vector<double> alpha(N), next(N);

  for (int j=0;j<N;++j) alpha[j] = log_pi_[j] + log_B_[j][obs[0]];

  for (int t=1; t<T; ++t) {
    for (int j=0;j<N;++j) {
      std::vector<double> terms; terms.reserve(N);
      for (int i=0;i<N;++i) terms.push_back(alpha[i] + log_A_[i][j]);
      double lse = logsumexp(terms);
      next[j] = lse + log_B_[j][obs[t]];
    }
    alpha = next;
  }
  return logsumexp(alpha);
}

std::string HMM::viterbi_path(const std::vector<int>& obs) const {
  const int N = 2;
  const int T = static_cast<int>(obs.size());
  std::vector<std::vector<double>> delta(T, std::vector<double>(N));
  std::vector<std::vector<int>> psi(T, std::vector<int>(N, 0));

  for (int j=0;j<N;++j) {
    delta[0][j] = log_pi_[j] + log_B_[j][obs[0]];
    psi[0][j] = 0;
  }

  for (int t=1; t<T; ++t) {
    for (int j=0;j<N;++j) {
      double best_val = -std::numeric_limits<double>::infinity();
      int best_i = 0;
      for (int i=0;i<N;++i) {
        double val = delta[t-1][i] + log_A_[i][j];
        if (val > best_val) { best_val = val; best_i = i; }
      }
      delta[t][j] = best_val + log_B_[j][obs[t]];
      psi[t][j]   = best_i;
    }
  }

  int best_last = (delta[T-1][0] > delta[T-1][1]) ? 0 : 1;
  std::string path(T, 'H');
  int s = best_last;
  for (int t=T-1; t>=0; --t) {
    path[t] = (s==0 ? 'H' : 'L');
    s = (t>0 ? psi[t][s] : s);
  }
  return path;
}

double HMM::evaluar(const std::string& seq) {
  auto obs = encode(seq);
  double logp = forward_log(obs);
  return std::exp(logp);
}

std::string HMM::reconocer(const std::string& seq) {
  auto obs = encode(seq);
  return viterbi_path(obs);
}
