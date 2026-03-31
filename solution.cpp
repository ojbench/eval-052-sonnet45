#include<iostream>
#include<algorithm>
#include<cstring>
#include<cstdlib>

class term {
 public:
    int a, b, c, d;

    term() {}
    term(int _a, int _b, int _c, int _d) {
        a = _a; b = _b; c = _c; d = _d;
    }
    bool operator == (const term &obj) const {
        return b == obj.b && c == obj.c && d == obj.d;
    }
    bool operator != (const term &obj) const {
        return b != obj.b || c != obj.c || d != obj.d;
    }
    bool operator < (const term &obj) const {
        if (b != obj.b) return b > obj.b;
        if (c != obj.c) return c > obj.c;
        return d > obj.d;
    }
};

class poly {
 public:
    int n;
    term *t;

    poly() {n = 0; t = NULL;}
    poly(int _n) {
        n = _n;
        t = new term[n];
    }
    poly(const poly &p) {
        n = p.n;
        t = new term[n];
        for (int i = 0; i < n; ++i) {
            t[i] = p.t[i];
        }
    }
    void simplify() {
        if (n == 0) return;
        std::sort(t, t + n);

        int cnt = 0;
        for (int i = 0; i < n; ++i) {
            if (i == 0 || t[i] != t[cnt - 1]) {
                t[cnt++] = t[i];
            } else {
                t[cnt - 1].a += t[i].a;
            }
        }

        int new_cnt = 0;
        for (int i = 0; i < cnt; ++i) {
            if (t[i].a != 0) {
                t[new_cnt++] = t[i];
            }
        }
        n = new_cnt;
    }
    poly operator + (const poly &obj) const {
        poly ans(n + obj.n);
        for (int i = 0; i < n; ++i) ans.t[i] = t[i];
        for (int i = 0; i < obj.n; ++i) ans.t[i + n] = obj.t[i];
        ans.simplify();
        return ans;
    }
    poly operator - (const poly &obj) const {
        poly ans(n + obj.n);
        for (int i = 0; i < n; ++i) ans.t[i] = t[i];
        for (int i = 0; i < obj.n; ++i) {
            ans.t[i + n] = obj.t[i];
            ans.t[i + n].a *= -1;
        }
        ans.simplify();
        return ans;
    }
    poly operator * (const poly &obj) const {
        poly ans(n * obj.n);
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < obj.n; ++j) {
                ans.t[i * obj.n + j].a = t[i].a * obj.t[j].a;
                ans.t[i * obj.n + j].b = t[i].b + obj.t[j].b;
                ans.t[i * obj.n + j].c = t[i].c + obj.t[j].c;
                ans.t[i * obj.n + j].d = t[i].d + obj.t[j].d;
            }
        }
        ans.simplify();
        return ans;
    }
    poly& operator = (const poly &obj) {
        if (&obj == this) return *this;
        n = obj.n;
        if (t != NULL) delete []t;
        t = new term[n];
        for (int i = 0; i < n; ++i) {
            t[i] = obj.t[i];
        }
        return *this;
    }
    poly derivate() const {
        int max_terms = n * 4; // Upper bound for derivative terms
        poly ans(max_terms);
        int cnt = 0;

        for (int i = 0; i < n; ++i) {
            // Derivative of x^b: b * x^(b-1)
            if (t[i].b > 0) {
                ans.t[cnt].a = t[i].a * t[i].b;
                ans.t[cnt].b = t[i].b - 1;
                ans.t[cnt].c = t[i].c;
                ans.t[cnt].d = t[i].d;
                cnt++;
            }

            // Derivative of sin^c(x): c * sin^(c-1)(x) * cos(x)
            if (t[i].c > 0) {
                ans.t[cnt].a = t[i].a * t[i].c;
                ans.t[cnt].b = t[i].b;
                ans.t[cnt].c = t[i].c - 1;
                ans.t[cnt].d = t[i].d + 1;
                cnt++;
            }

            // Derivative of cos^d(x): -d * cos^(d-1)(x) * sin(x)
            if (t[i].d > 0) {
                ans.t[cnt].a = -t[i].a * t[i].d;
                ans.t[cnt].b = t[i].b;
                ans.t[cnt].c = t[i].c + 1;
                ans.t[cnt].d = t[i].d - 1;
                cnt++;
            }
        }

        ans.n = cnt;
        ans.simplify();
        return ans;
    }
    ~poly() {
        if (t != NULL) delete []t;
    }
};

class frac {
 public:
    poly p, q;

    frac() {
        p = poly(1);
        p.t[0] = term(0, 0, 0, 0);
        q = poly(1);
        q.t[0] = term(1, 0, 0, 0);
    }
    frac(int x) {
        p = poly(1);
        p.t[0] = term(x, 0, 0, 0);
        q = poly(1);
        q.t[0] = term(1, 0, 0, 0);
    }
    frac(term _p) {
        q = poly(1);
        q.t[0] = term(1, 0, 0, 0);
        p = poly(1);
        p.t[0] = _p;
    }
    frac(poly _p, poly _q) : p(_p), q(_q) {}

    frac operator + (const frac &obj) const {
        return frac(p * obj.q + q * obj.p, q * obj.q);
    }
    frac operator - (const frac &obj) const {
        return frac(p * obj.q - q * obj.p, q * obj.q);
    }
    frac operator * (const frac &obj) const {
        return frac(p * obj.p, q * obj.q);
    }
    frac operator / (const frac &obj) const {
        return frac(p * obj.q, q * obj.p);
    }
    frac derivate() const {
        poly p_prime = p.derivate();
        poly q_prime = q.derivate();
        return frac(p_prime * q - q_prime * p, q * q);
    }

    void output_term(const term &t) {
        bool need_coef = true;

        // Handle coefficient
        if (t.b == 0 && t.c == 0 && t.d == 0) {
            std::cout << t.a;
            return;
        }

        if (t.a == 1) {
            // Don't print coefficient
            need_coef = false;
        } else if (t.a == -1) {
            std::cout << "-";
            need_coef = false;
        } else {
            std::cout << t.a;
        }

        // Handle x^b
        if (t.b > 0) {
            std::cout << "x";
            if (t.b > 1) std::cout << "^" << t.b;
        }

        // Handle sin^c(x)
        if (t.c > 0) {
            std::cout << "sin";
            if (t.c > 1) std::cout << "^" << t.c;
            std::cout << "x";
        }

        // Handle cos^d(x)
        if (t.d > 0) {
            std::cout << "cos";
            if (t.d > 1) std::cout << "^" << t.d;
            std::cout << "x";
        }
    }

    void output_poly(const poly &poly_obj) {
        if (poly_obj.n == 0) {
            std::cout << "0";
            return;
        }

        for (int i = 0; i < poly_obj.n; ++i) {
            if (i > 0) {
                if (poly_obj.t[i].a > 0) std::cout << "+";
            }
            output_term(poly_obj.t[i]);
        }
    }

    void output() {
        // Special case: numerator is 0
        if (p.n == 0) {
            std::cout << "0" << std::endl;
            return;
        }

        // Special case: denominator is 1
        if (q.n == 1 && q.t[0].a == 1 && q.t[0].b == 0 && q.t[0].c == 0 && q.t[0].d == 0) {
            output_poly(p);
            std::cout << std::endl;
            return;
        }

        // General case
        if (p.n > 1) std::cout << "(";
        output_poly(p);
        if (p.n > 1) std::cout << ")";
        std::cout << "/";
        if (q.n > 1) std::cout << "(";
        output_poly(q);
        if (q.n > 1) std::cout << ")";
        std::cout << std::endl;
    }
};

// Forward declarations
frac parse_expression(char *s, int &pos, int n);
frac parse_mul_div(char *s, int &pos, int n);
frac parse_atom(char *s, int &pos, int n);

// Parse a single term (number, variable, or parenthesized expression)
frac parse_atom(char *s, int &pos, int n) {
    // Skip whitespace
    while (pos < n && s[pos] == ' ') pos++;

    if (pos >= n) return frac(0);

    // Handle parentheses
    if (s[pos] == '(') {
        pos++; // skip '('
        frac result = parse_expression(s, pos, n);
        if (pos < n && s[pos] == ')') pos++; // skip ')'
        return result;
    }

    // Handle negative sign for atoms
    int sign = 1;
    if (s[pos] == '-') {
        sign = -1;
        pos++;
        // Check if it's a parenthesis after minus
        if (pos < n && s[pos] == '(') {
            pos++;
            frac result = parse_expression(s, pos, n);
            if (pos < n && s[pos] == ')') pos++;
            poly neg_p = result.p;
            for (int i = 0; i < neg_p.n; ++i) {
                neg_p.t[i].a *= -1;
            }
            return frac(neg_p, result.q);
        }
    } else if (s[pos] == '+') {
        pos++;
    }

    // Parse coefficient
    int coef = 0;
    bool has_digit = false;
    while (pos < n && s[pos] >= '0' && s[pos] <= '9') {
        coef = coef * 10 + (s[pos] - '0');
        pos++;
        has_digit = true;
    }

    if (!has_digit) coef = 1;
    coef *= sign;

    int x_pow = 0, sin_pow = 0, cos_pow = 0;

    // Parse x, sinx, cosx in any order
    bool parsed_something = true;
    while (parsed_something && pos < n) {
        parsed_something = false;

        if (s[pos] == 'x') {
            pos++;
            parsed_something = true;
            if (pos < n && s[pos] == '^') {
                pos++;
                int exp = 0;
                while (pos < n && s[pos] >= '0' && s[pos] <= '9') {
                    exp = exp * 10 + (s[pos] - '0');
                    pos++;
                }
                x_pow = exp;
            } else {
                x_pow = 1;
            }
        } else if (pos + 3 <= n && s[pos] == 's' && s[pos+1] == 'i' && s[pos+2] == 'n') {
            pos += 3;
            parsed_something = true;
            if (pos < n && s[pos] == '^') {
                pos++;
                int exp = 0;
                while (pos < n && s[pos] >= '0' && s[pos] <= '9') {
                    exp = exp * 10 + (s[pos] - '0');
                    pos++;
                }
                sin_pow = exp;
            } else {
                sin_pow = 1;
            }
            if (pos < n && s[pos] == 'x') pos++;
        } else if (pos + 3 <= n && s[pos] == 'c' && s[pos+1] == 'o' && s[pos+2] == 's') {
            pos += 3;
            parsed_something = true;
            if (pos < n && s[pos] == '^') {
                pos++;
                int exp = 0;
                while (pos < n && s[pos] >= '0' && s[pos] <= '9') {
                    exp = exp * 10 + (s[pos] - '0');
                    pos++;
                }
                cos_pow = exp;
            } else {
                cos_pow = 1;
            }
            if (pos < n && s[pos] == 'x') pos++;
        }
    }

    poly p(1);
    p.t[0] = term(coef, x_pow, sin_pow, cos_pow);
    poly q(1);
    q.t[0] = term(1, 0, 0, 0);
    return frac(p, q);
}

// Parse multiplication and division (higher precedence)
frac parse_mul_div(char *s, int &pos, int n) {
    frac left = parse_atom(s, pos, n);

    while (pos < n && (s[pos] == '*' || s[pos] == '/')) {
        char op = s[pos];
        pos++;
        frac right = parse_atom(s, pos, n);

        if (op == '*') {
            left = left * right;
        } else {
            left = left / right;
        }
    }

    return left;
}

// Parse addition and subtraction (lower precedence)
frac parse_expression(char *s, int &pos, int n) {
    frac left = parse_mul_div(s, pos, n);

    while (pos < n && (s[pos] == '+' || s[pos] == '-')) {
        char op = s[pos];
        pos++;
        frac right = parse_mul_div(s, pos, n);

        if (op == '+') {
            left = left + right;
        } else {
            left = left - right;
        }
    }

    return left;
}

void solve(char *s, int n) {
    int pos = 0;
    frac f = parse_expression(s, pos, n);
    f.output();
    frac df = f.derivate();
    df.output();
}

int main() {
    std::string str;
    std::cin >> str;
    int n = str.length();
    char *s = new char[n + 2]{0};
    for (int i = 0; i < n; ++i) s[i] = str[i];
    solve(s, n);
    delete []s;
    return 0;
}
