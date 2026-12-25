#!/usr/bin/env python3
"""Rewrite generated real-emission matrix elements (matrixHard_*, written by generate_hard.wl) for speed.

In each function the expression `const double res = ...;` (partial fractions with expanded numerators, or
FormCalc's form of products of propagators, see keepPartialFractions in generate_hard.wl) is rewritten in two
exact steps:
  1. every division by a product of denominators, e.g. /(27.*(S*S)*pow<2>(MassGlu2 - S35)), becomes a
     multiplication by reciprocals computed once per call (rD0 = 1./(MassGlu2 - S35), ...);
  2. the remaining polynomial in the invariants, masses and reciprocals is optimised by FORM (Format O3:
     Horner schemes and common subexpressions) and written back as straight-line C++.
Only the rounding changes; the output is reproducible (fixed numbering of the FORM symbols).
The partial fractions become 2-4 times faster, FormCalc's form about 5 times.

Usage: optimize_hard.py [--form <form executable>] <file.cpp>...   (files are rewritten in place;
files already optimised are skipped). FORM: the one shipped with FormCalc, or $FORM, or `form` in PATH.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction

MARKER = '// optimised by optimize_hard.py'
RES = re.compile(r'(\s*)const double res\s*=(.*);\s*$')


def match_paren(s, i):
   """index of the parenthesis closing the one at s[i]"""
   depth = 0
   for j in range(i, len(s)):
      if s[j] == '(':
         depth += 1
      elif s[j] == ')':
         depth -= 1
         if depth == 0:
            return j
   raise ValueError(f'unbalanced parentheses in {s[i:i + 80]}...')


def split_top(s, sep):
   """split s at the separator sep outside parentheses"""
   out, depth, cur = [], 0, ''
   for c in s:
      depth += (c == '(') - (c == ')')
      if c == sep and depth == 0:
         out.append(cur)
         cur = ''
      else:
         cur += c
   return out + [cur]


def strip(f):
   """remove white space and enclosing parentheses"""
   f = f.strip()
   while f.startswith('(') and match_paren(f, 0) == len(f) - 1:
      f = f[1:-1].strip()
   return f


def is_sum(x):
   """has x a + or a binary - outside parentheses?"""
   x, depth = strip(x), 0
   for n, c in enumerate(x):
      depth += (c == '(') - (c == ')')
      if c in '+-' and depth == 0 and n > 0 and x[n - 1] not in 'eE*/(':
         return True
   return False


NUMBER = re.compile(r'(?:\d+\.?\d*|\.\d+)')
DIVISOR = re.compile(r'/\s*(\(|pow<\d>\(|(?:\d+\.?\d*|\.\d+)(?![\w.])|[A-Za-z_]\w*(?![\w(]))')


def hoist_divisions(expr, recips):
   """replace each division by a multiplication with reciprocals; recips maps denominator -> name.
   Numerical divisors become rational factors written as (p/q) for FORM."""
   expr = re.sub(r'pow<-(\d)>\(', r'1/pow<\1>(', expr)  # negative powers: divisions
   out, i = '', 0
   while True:
      m = DIVISOR.search(expr, i)
      if not m:
         return out + expr[i:]
      k = m.start()
      if m.group(1) == '(':
         j = match_paren(expr, m.end() - 1)
         den = expr[m.end():j]
      elif m.group(1).startswith('pow'):
         j = match_paren(expr, m.end() - 1)
         den = expr[m.start(1):j + 1]
      else:  # a number or a variable
         j = m.end() - 1
         den = m.group(1)
      const, factors = Fraction(1), []
      for f in [den] if is_sum(den) else split_top(den, '*'):
         f = strip(f)
         if NUMBER.fullmatch(f):
            const *= Fraction(f)
            continue
         power, base = 1, f
         mp = re.fullmatch(r'pow<(\d)>\((.*)\)', f)
         if mp:
            power, base = int(mp.group(1)), strip(mp.group(2))
         sq = split_top(base, '*')
         if len(sq) == 2 and strip(sq[0]) == strip(sq[1]):  # (S*S)
            power, base = 2 * power, strip(sq[0])
         if base not in recips:
            recips[base] = f'rD{len(recips)}'
         factors += [recips[base]] * power
      if const != 1:
         factors.insert(0, f'({const.denominator}/{const.numerator})')
      out += expr[i:k] + '*(' + '*'.join(factors) + ')'
      i = j + 1


def to_form(e):
   """C++ -> FORM syntax: pow<k>(X) -> (X)^k, decimal literals -> rationals"""
   while True:
      m = re.search(r'pow<(\d)>\(', e)
      if not m:
         break
      j = match_paren(e, m.end() - 1)
      e = e[:m.start()] + '(' + e[m.end():j] + ')^' + m.group(1) + e[j + 1:]
   def rational(m):
      q = Fraction(m.group(0))
      return str(q.numerator) if q.denominator == 1 else f'({q.numerator}/{q.denominator})'
   return re.sub(r'(?<![\w.])(?:\d+\.\d*|\.\d+|\d+)(?![\w.])', rational, e)


def form_optimise(expr, form):
   """optimise the FORM expression expr; returns (temporaries, C statements, result expression)"""
   # longest first (no name is replaced inside a longer one), then alphabetical: a fixed numbering of the
   # FORM symbols, so that the output doesn't depend on Python's string hashing
   names = sorted(set(re.findall(r'\b[A-Za-z_]\w*\b', expr)), key=lambda n: (-len(n), n))
   to_sym = {n: f'x{k}' for k, n in enumerate(names)}
   from_sym = {v: k for k, v in to_sym.items()}
   fexpr = re.sub(r'\b[A-Za-z_]\w*\b', lambda m: to_sym[m.group(0)], expr)
   with tempfile.TemporaryDirectory() as d:
      with open(os.path.join(d, 'opt.frm'), 'w') as f:
         f.write(f'''#-
Off statistics;
Symbols {",".join(to_sym.values())};
Local F = {fexpr};
.sort
Format O3;
Format C;
#Optimize F
#write <out.c> "%O"
#write <out.c> "RESULT = %E;" F
.end
''')
      r = subprocess.run([form, '-q', 'opt.frm'], cwd=d, capture_output=True, text=True)
      out_c = os.path.join(d, 'out.c')
      if r.returncode or not os.path.exists(out_c):
         sys.exit(f'FORM failed:\n{r.stdout}{r.stderr}')
      code = open(out_c).read()
   code = re.sub(r'\n\s*', '', code)
   statements = []
   for s in code.split(';'):
      s = s.strip()
      if not s:
         continue
      lhs, rhs = (x.strip() for x in s.split('=', 1))
      rhs = re.sub(r'\bx\d+\b', lambda m: from_sym[m.group(0)], rhs)
      rhs = re.sub(r'\bZ(\d+)_', r'Z\1', rhs)
      # FORM writes rationals as 1./3.: as double constants, so that no division is left
      rhs = re.sub(r'(?<![\w.])(\d+)\./(\d+)\.(?![\d])', lambda m: repr(int(m.group(1)) / int(m.group(2))), rhs)
      rhs = re.sub(r'\bpow\(([^,()]+),(\d+)\)', r'pow<\2>(\1)', rhs)
      if 'pow(' in rhs:
         sys.exit(f'unexpected power in the FORM output: {rhs}')
      statements.append((re.sub(r'\bZ(\d+)_', r'Z\1', lhs), rhs))
   temps = sorted({l for l, _ in statements if l != 'RESULT'}, key=lambda z: int(z[1:]))
   return temps, statements


def optimise_function(text, form):
   lines = text.split('\n')
   idx = [n for n, l in enumerate(lines) if RES.match(l)]
   if not idx:
      return text
   if len(idx) > 1:
      sys.exit('more than one "const double res =" in a function')
   n = idx[0]
   indent, expr = RES.match(lines[n]).groups()
   used = set(re.findall(r'\b[A-Za-z_]\w*\b', text))
   if any(re.fullmatch(r'Z\d+|rD\d+', u) for u in used):
      sys.exit('names Z<n> or rD<n> already used in the function')
   recips = {}
   temps, statements = form_optimise(to_form(hoist_divisions(expr, recips)), form)
   new = [f'{indent}const double {name} = 1./({den});' for den, name in recips.items()]
   if temps:
      new.append(f'{indent}double {", ".join(temps)};')
   for lhs, rhs in statements:
      new.append(f'{indent}const double res = {rhs};' if lhs == 'RESULT' else f'{indent}{lhs} = {rhs};')
   return '\n'.join(lines[:n] + new + lines[n + 1:])


def find_form(given):
   for c in [given, os.environ.get('FORM'), shutil.which('form'),
             os.path.expanduser('~/HEP-software/FormCalc-9.10/Linux-x86-64/form')]:
      if c and os.access(c, os.X_OK):
         return c
   sys.exit('FORM not found: give --form or set $FORM')


def main():
   ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
   ap.add_argument('--form')
   ap.add_argument('files', nargs='+')
   args = ap.parse_args()
   form = find_form(args.form)
   for path in args.files:
      src = open(path).read()
      if MARKER in src:
         print(f'{path}: already optimised, skipped')
         continue
      parts = re.split(r'(?=^(?:[\w:<> ]+ )?double \w+::matrixHard\w*\()', src, flags=re.M)
      out = ''.join(optimise_function(p, form) for p in parts)
      if out == src:
         print(f'{path}: no "const double res =", unchanged')
         continue
      with open(path, 'w') as f:
         f.write(MARKER + '\n' + out)
      print(f'{path}: optimised')


if __name__ == '__main__':
   main()
