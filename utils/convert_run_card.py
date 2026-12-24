#!/usr/bin/env python3
"""Converts RSymSQCD run cards from the format before version 1.0.0 to the current one.

usage: convert_run_card.py <card.ini>... (converts in place; cards already in the new format are left alone)

  [collider setup] -> [collider], sqrt_S -> sqrt_s
  [technical parameters] -> [technical], dS -> delta_s, dC -> delta_c,
  WidthOverMass < 0 -> scheme = DR, WidthOverMass > 0 -> scheme = DS and width_over_mass = <value>,
  eta_sign, delta -> [developer] (left out when they have their default values -1 and 0)

Comments and the order of the other lines are kept.
"""
import re
import sys

ENTRY = re.compile(r"^(\s*)([A-Za-z_]+)(\s*=\s*)(.*?)\s*$")


def convert(text):
   out = []
   developer = []
   section = None
   for line in text.splitlines():
      stripped = line.strip()
      if stripped.startswith("["):
         section = stripped
         if section == "[collider setup]":
            line = "[collider]"
         elif section == "[technical parameters]":
            line = "[technical]"
         out.append(line)
         continue
      m = ENTRY.match(line)
      if not m or stripped.startswith(("#", ";")):
         out.append(line)
         continue
      indent, key, eq, value = m.groups()
      if section == "[collider setup]" and key == "sqrt_S":
         out.append(f"{indent}sqrt_s{eq}{value}")
      elif section == "[technical parameters]":
         if key == "dS":
            out.append(f"{indent}delta_s{eq}{value}")
         elif key == "dC":
            out.append(f"{indent}delta_c{eq}{value}")
         elif key == "WidthOverMass":
            if float(value) < 0:
               out.append(f"{indent}scheme{eq}DR")
            else:
               out.append(f"{indent}scheme{eq}DS")
               out.append(f"{indent}width_over_mass{eq}{value}")
         elif key == "eta_sign":
            if float(value) != -1:
               developer.append(f"eta_sign = {int(float(value))}")
         elif key == "delta":
            if float(value) != 0:
               developer.append(f"delta = {value}")
         else:
            out.append(line)
      else:
         out.append(line)
   if developer:
      while out and not out[-1].strip():
         out.pop()
      out += ["", "[developer]"] + developer
   return "\n".join(out) + "\n"


def main():
   if len(sys.argv) < 2:
      sys.exit(__doc__)
   for path in sys.argv[1:]:
      with open(path) as f:
         text = f.read()
      if "[collider setup]" not in text and "[technical parameters]" not in text:
         print(f"{path}: already in the new format")
         continue
      with open(path, "w") as f:
         f.write(convert(text))
      print(f"{path}: converted")


if __name__ == "__main__":
   main()
