// Continued-fraction core of pell.py in C++ (GMP for the convergents, __int128 for the scan).
// Line protocol on stdin/stdout, one request per line:
//   U D          -> "x y": fundamental solution of x^2 - D y^2 = 1
//   F D m z      -> LMM for X^2 - D Y^2 = m with Q0 = |m|, P0 = z (z^2 = D mod |m|): lines "X Y" (convergents with
//                   norm exactly m within one period), then "end"
// D must not be a square; if D >= 2^100 the answer is "big" (pell.py then does it in Python).
// build: g++ -O2 -o pellc pellc.cpp -lgmpxx -lgmp
#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;
typedef __int128 L;

static L to128(const mpz_class& z) {           // |z| < 2^126 assumed
    mpz_class a = abs(z); L r = 0;
    string s = a.get_str(16);
    for (char c : s) r = r*16 + (isdigit(c) ? c - '0' : c - 'a' + 10);
    return z < 0 ? -r : r;
}
static mpz_class from128(L v) {
    bool neg = v < 0; if (neg) v = -v;
    string s; if (v == 0) s = "0";
    while (v > 0) { s += char('0' + (int)(v % 10)); v /= 10; }
    reverse(s.begin(), s.end());
    mpz_class r(s); return neg ? mpz_class(-r) : r;
}
static L floordiv(L a, L b) { L q = a / b; if ((a % b != 0) && ((a < 0) != (b < 0))) q--; return q; }

int main() {
    ios::sync_with_stdio(false);
    string line;
    while (getline(cin, line)) {
        istringstream in(line); string op; in >> op;
        if (op == "U") {
            string Ds; in >> Ds; mpz_class Dz(Ds);
            if (mpz_sizeinbase(Dz.get_mpz_t(), 2) > 100) { cout << "big" << endl; continue; }
            L D = to128(Dz); mpz_class sq; mpz_sqrt(sq.get_mpz_t(), Dz.get_mpz_t()); L a0 = to128(sq);
            L P = 0, Q = 1, a = a0; vector<L> seq{a0};
            while (true) {
                P = a*Q - P; Q = (D - P*P)/Q; a = (a0 + P)/Q;
                if (Q == 1) break;
                seq.push_back(a);
            }
            mpz_class h0 = 1, h1 = from128(seq[0]), k0 = 0, k1 = 1, t;
            for (size_t i = 1; i < seq.size(); i++) {
                mpz_class ai = from128(seq[i]);
                t = ai*h1 + h0; h0 = h1; h1 = t;
                t = ai*k1 + k0; k0 = k1; k1 = t;
            }
            mpz_class n = h1*h1 - Dz*k1*k1;
            if (n == 1) cout << h1 << " " << k1 << endl;
            else if (n == -1) { mpz_class x = h1*h1 + Dz*k1*k1, y = 2*h1*k1; cout << x << " " << y << endl; }
            else cout << "error" << endl;
        } else if (op == "F") {
            string Ds, ms, zs; in >> Ds >> ms >> zs; mpz_class Dz(Ds), mz(ms), zz(zs);
            if (mpz_sizeinbase(Dz.get_mpz_t(), 2) > 100 || mpz_sizeinbase(mz.get_mpz_t(), 2) > 100) {
                cout << "big" << endl; continue; }
            L D = to128(Dz), m = to128(mz), z = to128(zz), am = m < 0 ? -m : m;
            mpz_class sq; mpz_sqrt(sq.get_mpz_t(), Dz.get_mpz_t()); L sD = to128(sq);
            // pass 1: small-integer scan, record partial quotients and steps with |Q| = 1, stop at a repeated (P,Q)
            // stop after one full period: once (P + sqrt D)/Q is reduced (Q > 0, 0 < P <= sqrt D,
            // sqrt D - P < Q <= sqrt D + P) the expansion is purely periodic, so remember that state
            L P = z, Q = am; vector<L> as; vector<long> hits; long i = 0; bool red = false; L Pr = 0, Qr = 0;
            while (i < 200000000) {
                L a = Q > 0 ? floordiv(P + sD, Q) : -floordiv(P + sD, -Q) - 1;
                as.push_back(a);
                if (Q == 1 || Q == -1) hits.push_back(i);
                if (red && P == Pr && Q == Qr) break;
                if (!red && Q > 0 && P > 0 && P <= sD && sD - P < Q && Q <= sD + P) { red = true; Pr = P; Qr = Q; }
                L P2 = a*Q - P; Q = (D - P2*P2)/Q; P = P2; i++;
            }
            if (!hits.empty()) {
                set<long> want; for (long h : hits) { want.insert(h-1); want.insert(h); want.insert(h+1); }
                long last = *want.rbegin();
                mpz_class Gm2 = from128(-z), Gm1 = from128(am), Bm2 = 1, Bm1 = 0, t;
                for (long k = 0; k <= last && k < (long)as.size(); k++) {
                    if (want.count(k) && Gm1*Gm1 - Dz*Bm1*Bm1 == mz) cout << abs(Gm1) << " " << abs(Bm1) << "\n";
                    mpz_class ak = from128(as[k]);
                    t = ak*Gm1 + Gm2; Gm2 = Gm1; Gm1 = t;
                    t = ak*Bm1 + Bm2; Bm2 = Bm1; Bm1 = t;
                }
            }
            cout << "end" << endl;
        }
    }
}
