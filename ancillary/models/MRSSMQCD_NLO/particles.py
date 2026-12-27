# This file was automatically created by FeynRules 2.3.15
# Mathematica version: 9.0 for Linux x86 (64-bit) (February 7, 2013)
# Date: Wed 17 Feb 2016 19:40:50


from __future__ import division
from object_library import all_particles, Particle
import parameters as Param

import propagators as Prop

a = Particle(pdg_code = 22,
             name = 'a',
             antiname = 'a',
             spin = 3,
             color = 1,
             mass = Param.ZERO,
             width = Param.ZERO,
             texname = 'a',
             antitexname = 'a',
             charge = 0,
             GhostNumber = 0,
             LeptonNumber = 0,
             Y = 0)

Z = Particle(pdg_code = 23,
             name = 'Z',
             antiname = 'Z',
             spin = 3,
             color = 1,
             mass = Param.MZ,
             width = Param.WZ,
             texname = 'Z',
             antitexname = 'Z',
             charge = 0,
             GhostNumber = 0,
             LeptonNumber = 0,
             Y = 0)

W__plus__ = Particle(pdg_code = 24,
                     name = 'W+',
                     antiname = 'W-',
                     spin = 3,
                     color = 1,
                     mass = Param.MW,
                     width = Param.WW,
                     texname = 'W+',
                     antitexname = 'W-',
                     charge = 1,
                     GhostNumber = 0,
                     LeptonNumber = 0,
                     Y = 0)

W__minus__ = W__plus__.anti()

g = Particle(pdg_code = 21,
             name = 'g',
             antiname = 'g',
             spin = 3,
             color = 8,
             mass = Param.ZERO,
             width = Param.ZERO,
             texname = 'g',
             antitexname = 'g',
             charge = 0,
             GhostNumber = 0,
             LeptonNumber = 0,
             Y = 0)

ghA = Particle(pdg_code = 9000001,
               name = 'ghA',
               antiname = 'ghA~',
               spin = -1,
               color = 1,
               mass = Param.ZERO,
               width = Param.ZERO,
               texname = 'ghA',
               antitexname = 'ghA~',
               charge = 0,
               GhostNumber = 1,
               LeptonNumber = 0,
               Y = 0)

ghA__tilde__ = ghA.anti()

ghZ = Particle(pdg_code = 9000002,
               name = 'ghZ',
               antiname = 'ghZ~',
               spin = -1,
               color = 1,
               mass = Param.MZ,
               width = Param.WZ,
               texname = 'ghZ',
               antitexname = 'ghZ~',
               charge = 0,
               GhostNumber = 1,
               LeptonNumber = 0,
               Y = 0)

ghZ__tilde__ = ghZ.anti()

ghWp = Particle(pdg_code = 9000003,
                name = 'ghWp',
                antiname = 'ghWp~',
                spin = -1,
                color = 1,
                mass = Param.MW,
                width = Param.WW,
                texname = 'ghWp',
                antitexname = 'ghWp~',
                charge = 1,
                GhostNumber = 1,
                LeptonNumber = 0,
                Y = 0)

ghWp__tilde__ = ghWp.anti()

ghWm = Particle(pdg_code = 9000004,
                name = 'ghWm',
                antiname = 'ghWm~',
                spin = -1,
                color = 1,
                mass = Param.MW,
                width = Param.WW,
                texname = 'ghWm',
                antitexname = 'ghWm~',
                charge = -1,
                GhostNumber = 1,
                LeptonNumber = 0,
                Y = 0)

ghWm__tilde__ = ghWm.anti()

ghG = Particle(pdg_code = 82,
               name = 'ghG',
               antiname = 'ghG~',
               spin = -1,
               color = 8,
               mass = Param.ZERO,
               width = Param.ZERO,
               texname = 'ghG',
               antitexname = 'ghG~',
               charge = 0,
               GhostNumber = 1,
               LeptonNumber = 0,
               Y = 0)

ghG__tilde__ = ghG.anti()

ve = Particle(pdg_code = 12,
              name = 've',
              antiname = 've',
              spin = 2,
              color = 1,
              mass = Param.Mnu,
              width = Param.ZERO,
              texname = 've',
              antitexname = 've',
              charge = 0,
              GhostNumber = 0,
              LeptonNumber = -1,
              Y = 0)

vm = Particle(pdg_code = 14,
              name = 'vm',
              antiname = 'vm',
              spin = 2,
              color = 1,
              mass = Param.Mnu,
              width = Param.ZERO,
              texname = 'vm',
              antitexname = 'vm',
              charge = 0,
              GhostNumber = 0,
              LeptonNumber = -1,
              Y = 0)

vt = Particle(pdg_code = 16,
              name = 'vt',
              antiname = 'vt',
              spin = 2,
              color = 1,
              mass = Param.Mnu,
              width = Param.ZERO,
              texname = 'vt',
              antitexname = 'vt',
              charge = 0,
              GhostNumber = 0,
              LeptonNumber = -1,
              Y = 0)

e__minus__ = Particle(pdg_code = 11,
                      name = 'e-',
                      antiname = 'e+',
                      spin = 2,
                      color = 1,
                      mass = Param.ZERO,
                      width = Param.ZERO,
                      texname = 'e-',
                      antitexname = 'e+',
                      charge = -1,
                      GhostNumber = 0,
                      LeptonNumber = 1,
                      Y = 0)

e__plus__ = e__minus__.anti()

mu__minus__ = Particle(pdg_code = 13,
                       name = 'mu-',
                       antiname = 'mu+',
                       spin = 2,
                       color = 1,
                       mass = Param.ZERO,
                       width = Param.ZERO,
                       texname = 'mu-',
                       antitexname = 'mu+',
                       charge = -1,
                       GhostNumber = 0,
                       LeptonNumber = 1,
                       Y = 0)

mu__plus__ = mu__minus__.anti()

ta__minus__ = Particle(pdg_code = 15,
                       name = 'ta-',
                       antiname = 'ta+',
                       spin = 2,
                       color = 1,
                       mass = Param.MTA,
                       width = Param.ZERO,
                       texname = 'ta-',
                       antitexname = 'ta+',
                       charge = -1,
                       GhostNumber = 0,
                       LeptonNumber = 1,
                       Y = 0)

ta__plus__ = ta__minus__.anti()

u = Particle(pdg_code = 2,
             name = 'u',
             antiname = 'u~',
             spin = 2,
             color = 3,
             mass = Param.ZERO,
             width = Param.ZERO,
             texname = 'u',
             antitexname = 'u~',
             charge = 2/3,
             GhostNumber = 0,
             LeptonNumber = 0,
             Y = 0)

u__tilde__ = u.anti()

c = Particle(pdg_code = 4,
             name = 'c',
             antiname = 'c~',
             spin = 2,
             color = 3,
             mass = Param.ZERO,
             width = Param.ZERO,
             texname = 'c',
             antitexname = 'c~',
             charge = 2/3,
             GhostNumber = 0,
             LeptonNumber = 0,
             Y = 0)

c__tilde__ = c.anti()

t = Particle(pdg_code = 6,
             name = 't',
             antiname = 't~',
             spin = 2,
             color = 3,
             mass = Param.MT,
             width = Param.WT,
             texname = 't',
             antitexname = 't~',
             charge = 2/3,
             GhostNumber = 0,
             LeptonNumber = 0,
             Y = 0)

t__tilde__ = t.anti()

d = Particle(pdg_code = 1,
             name = 'd',
             antiname = 'd~',
             spin = 2,
             color = 3,
             mass = Param.ZERO,
             width = Param.ZERO,
             texname = 'd',
             antitexname = 'd~',
             charge = -1/3,
             GhostNumber = 0,
             LeptonNumber = 0,
             Y = 0)

d__tilde__ = d.anti()

s = Particle(pdg_code = 3,
             name = 's',
             antiname = 's~',
             spin = 2,
             color = 3,
             mass = Param.ZERO,
             width = Param.ZERO,
             texname = 's',
             antitexname = 's~',
             charge = -1/3,
             GhostNumber = 0,
             LeptonNumber = 0,
             Y = 0)

s__tilde__ = s.anti()

b = Particle(pdg_code = 5,
             name = 'b',
             antiname = 'b~',
             spin = 2,
             color = 3,
             mass = Param.ZERO,
             width = Param.ZERO,
             texname = 'b',
             antitexname = 'b~',
             charge = -1/3,
             GhostNumber = 0,
             LeptonNumber = 0,
             Y = 0)

b__tilde__ = b.anti()

H = Particle(pdg_code = 25,
             name = 'H',
             antiname = 'H',
             spin = 1,
             color = 1,
             mass = Param.MH,
             width = Param.WH,
             texname = 'H',
             antitexname = 'H',
             charge = 0,
             GhostNumber = 0,
             LeptonNumber = 0,
             Y = 0)

G0 = Particle(pdg_code = 250,
              name = 'G0',
              antiname = 'G0',
              spin = 1,
              color = 1,
              mass = Param.MZ,
              width = Param.WZ,
              texname = 'G0',
              antitexname = 'G0',
              goldstone = True,
              charge = 0,
              GhostNumber = 0,
              LeptonNumber = 0,
              Y = 0)

G__plus__ = Particle(pdg_code = 251,
                     name = 'G+',
                     antiname = 'G-',
                     spin = 1,
                     color = 1,
                     mass = Param.MW,
                     width = Param.WW,
                     texname = 'G+',
                     antitexname = 'G-',
                     goldstone = True,
                     charge = 1,
                     GhostNumber = 0,
                     LeptonNumber = 0,
                     Y = 0)

G__minus__ = G__plus__.anti()

sig8s = Particle(pdg_code = 3000021,
                 name = 'sig8s',
                 antiname = 'sig8s',
                 spin = 1,
                 color = 8,
                 mass = Param.mOs,
                 width = Param.wOs,
                 texname = 'sig8s',
                 antitexname = 'sig8s',
                 charge = 0,
                 GhostNumber = 0,
                 LeptonNumber = 0,
                 Y = 0)

sig8p = Particle(pdg_code = 3000022,
                 name = 'sig8p',
                 antiname = 'sig8p',
                 spin = 1,
                 color = 8,
                 mass = Param.mOp,
                 width = Param.wOp,
                 texname = 'sig8p',
                 antitexname = 'sig8p',
                 charge = 0,
                 GhostNumber = 0,
                 LeptonNumber = 0,
                 Y = 0)

xglu = Particle(pdg_code = 1000021,
                name = 'xglu',
                antiname = 'xglu~',
                spin = 2,
                color = 8,
                mass = Param.MD3,
                width = Param.wdglu,
                texname = 'xglu',
                antitexname = 'xglu~',
                charge = 0,
                GhostNumber = 0,
                LeptonNumber = 0,
                Y = 0)

xglu__tilde__ = xglu.anti()

sul = Particle(pdg_code = 1000002,
               name = 'sul',
               antiname = 'sul~',
               spin = 1,
               color = 3,
               mass = Param.msul,
               width = Param.ZERO,
               texname = 'sul',
               antitexname = 'sul~',
               charge = 2/3,
               GhostNumber = 0,
               LeptonNumber = 0,
               Y = 0)

sul__tilde__ = sul.anti()

scl = Particle(pdg_code = 1000004,
               name = 'scl',
               antiname = 'scl~',
               spin = 1,
               color = 3,
               mass = Param.mscl,
               width = Param.ZERO,
               texname = 'scl',
               antitexname = 'scl~',
               charge = 2/3,
               GhostNumber = 0,
               LeptonNumber = 0,
               Y = 0)

scl__tilde__ = scl.anti()

stl = Particle(pdg_code = 1000006,
               name = 'stl',
               antiname = 'stl~',
               spin = 1,
               color = 3,
               mass = Param.mstl,
               width = Param.ZERO,
               texname = 'stl',
               antitexname = 'stl~',
               charge = 2/3,
               GhostNumber = 0,
               LeptonNumber = 0,
               Y = 0)

stl__tilde__ = stl.anti()

sur = Particle(pdg_code = 2000002,
               name = 'sur',
               antiname = 'sur~',
               spin = 1,
               color = 3,
               mass = Param.msur,
               width = Param.ZERO,
               texname = 'sur',
               antitexname = 'sur~',
               charge = 2/3,
               GhostNumber = 0,
               LeptonNumber = 0,
               Y = 0)

sur__tilde__ = sur.anti()

scr = Particle(pdg_code = 2000004,
               name = 'scr',
               antiname = 'scr~',
               spin = 1,
               color = 3,
               mass = Param.mscr,
               width = Param.ZERO,
               texname = 'scr',
               antitexname = 'scr~',
               charge = 2/3,
               GhostNumber = 0,
               LeptonNumber = 0,
               Y = 0)

scr__tilde__ = scr.anti()

str = Particle(pdg_code = 2000006,
               name = 'str',
               antiname = 'str~',
               spin = 1,
               color = 3,
               mass = Param.mstr,
               width = Param.ZERO,
               texname = 'str',
               antitexname = 'str~',
               charge = 2/3,
               GhostNumber = 0,
               LeptonNumber = 0,
               Y = 0)

str__tilde__ = str.anti()

sdl = Particle(pdg_code = 1000001,
               name = 'sdl',
               antiname = 'sdl~',
               spin = 1,
               color = 3,
               mass = Param.msdl,
               width = Param.ZERO,
               texname = 'sdl',
               antitexname = 'sdl~',
               charge = -1/3,
               GhostNumber = 0,
               LeptonNumber = 0,
               Y = 0)

sdl__tilde__ = sdl.anti()

ssl = Particle(pdg_code = 1000003,
               name = 'ssl',
               antiname = 'ssl~',
               spin = 1,
               color = 3,
               mass = Param.mssl,
               width = Param.ZERO,
               texname = 'ssl',
               antitexname = 'ssl~',
               charge = -1/3,
               GhostNumber = 0,
               LeptonNumber = 0,
               Y = 0)

ssl__tilde__ = ssl.anti()

sbl = Particle(pdg_code = 1000005,
               name = 'sbl',
               antiname = 'sbl~',
               spin = 1,
               color = 3,
               mass = Param.msbl,
               width = Param.ZERO,
               texname = 'sbl',
               antitexname = 'sbl~',
               charge = -1/3,
               GhostNumber = 0,
               LeptonNumber = 0,
               Y = 0)

sbl__tilde__ = sbl.anti()

sdr = Particle(pdg_code = 2000001,
               name = 'sdr',
               antiname = 'sdr~',
               spin = 1,
               color = 3,
               mass = Param.msdr,
               width = Param.ZERO,
               texname = 'sdr',
               antitexname = 'sdr~',
               charge = -1/3,
               GhostNumber = 0,
               LeptonNumber = 0,
               Y = 0)

sdr__tilde__ = sdr.anti()

ssr = Particle(pdg_code = 2000003,
               name = 'ssr',
               antiname = 'ssr~',
               spin = 1,
               color = 3,
               mass = Param.mssr,
               width = Param.ZERO,
               texname = 'ssr',
               antitexname = 'ssr~',
               charge = -1/3,
               GhostNumber = 0,
               LeptonNumber = 0,
               Y = 0)

ssr__tilde__ = ssr.anti()

sbr = Particle(pdg_code = 2000005,
               name = 'sbr',
               antiname = 'sbr~',
               spin = 1,
               color = 3,
               mass = Param.msbr,
               width = Param.ZERO,
               texname = 'sbr',
               antitexname = 'sbr~',
               charge = -1/3,
               GhostNumber = 0,
               LeptonNumber = 0,
               Y = 0)

sbr__tilde__ = sbr.anti()

