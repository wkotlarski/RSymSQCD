# This file was automatically created by FeynRules 2.3.15
# Mathematica version: 9.0 for Linux x86 (64-bit) (February 7, 2013)
# Date: Wed 17 Feb 2016 19:40:50


from object_library import all_vertices, Vertex
import particles as P
import couplings as C
import lorentz as L


V_1 = Vertex(name = 'V_1',
             particles = [ P.G0, P.G0, P.G0, P.G0 ],
             color = [ '1' ],
             lorentz = [ L.SSSS1 ],
             couplings = {(0,0):C.GC_24})

V_2 = Vertex(name = 'V_2',
             particles = [ P.G0, P.G0, P.G__minus__, P.G__plus__ ],
             color = [ '1' ],
             lorentz = [ L.SSSS1 ],
             couplings = {(0,0):C.GC_22})

V_3 = Vertex(name = 'V_3',
             particles = [ P.G__minus__, P.G__minus__, P.G__plus__, P.G__plus__ ],
             color = [ '1' ],
             lorentz = [ L.SSSS1 ],
             couplings = {(0,0):C.GC_23})

V_4 = Vertex(name = 'V_4',
             particles = [ P.G0, P.G0, P.H, P.H ],
             color = [ '1' ],
             lorentz = [ L.SSSS1 ],
             couplings = {(0,0):C.GC_22})

V_5 = Vertex(name = 'V_5',
             particles = [ P.G__minus__, P.G__plus__, P.H, P.H ],
             color = [ '1' ],
             lorentz = [ L.SSSS1 ],
             couplings = {(0,0):C.GC_22})

V_6 = Vertex(name = 'V_6',
             particles = [ P.H, P.H, P.H, P.H ],
             color = [ '1' ],
             lorentz = [ L.SSSS1 ],
             couplings = {(0,0):C.GC_24})

V_7 = Vertex(name = 'V_7',
             particles = [ P.G0, P.G0, P.H ],
             color = [ '1' ],
             lorentz = [ L.SSS1 ],
             couplings = {(0,0):C.GC_57})

V_8 = Vertex(name = 'V_8',
             particles = [ P.G__minus__, P.G__plus__, P.H ],
             color = [ '1' ],
             lorentz = [ L.SSS1 ],
             couplings = {(0,0):C.GC_57})

V_9 = Vertex(name = 'V_9',
             particles = [ P.H, P.H, P.H ],
             color = [ '1' ],
             lorentz = [ L.SSS1 ],
             couplings = {(0,0):C.GC_58})

V_10 = Vertex(name = 'V_10',
              particles = [ P.a, P.a, P.G__minus__, P.G__plus__ ],
              color = [ '1' ],
              lorentz = [ L.VVSS1 ],
              couplings = {(0,0):C.GC_6})

V_11 = Vertex(name = 'V_11',
              particles = [ P.a, P.G__minus__, P.G__plus__ ],
              color = [ '1' ],
              lorentz = [ L.VSS1, L.VSS3 ],
              couplings = {(0,0):C.GC_3,(0,1):C.GC_4})

V_12 = Vertex(name = 'V_12',
              particles = [ P.ghA, P.ghWm__tilde__, P.W__minus__ ],
              color = [ '1' ],
              lorentz = [ L.UUV1, L.UUV2 ],
              couplings = {(0,0):C.GC_3,(0,1):C.GC_3})

V_13 = Vertex(name = 'V_13',
              particles = [ P.ghA, P.ghWp__tilde__, P.W__plus__ ],
              color = [ '1' ],
              lorentz = [ L.UUV1, L.UUV2 ],
              couplings = {(0,0):C.GC_4,(0,1):C.GC_4})

V_14 = Vertex(name = 'V_14',
              particles = [ P.ghWm, P.ghA__tilde__, P.G__plus__ ],
              color = [ '1' ],
              lorentz = [ L.UUS1 ],
              couplings = {(0,0):C.GC_64})

V_15 = Vertex(name = 'V_15',
              particles = [ P.ghWm, P.ghA__tilde__, P.W__plus__ ],
              color = [ '1' ],
              lorentz = [ L.UUV1, L.UUV2 ],
              couplings = {(0,0):C.GC_3,(0,1):C.GC_3})

V_16 = Vertex(name = 'V_16',
              particles = [ P.ghWm, P.ghWm__tilde__, P.G0 ],
              color = [ '1' ],
              lorentz = [ L.UUS1 ],
              couplings = {(0,0):C.GC_59})

V_17 = Vertex(name = 'V_17',
              particles = [ P.ghWm, P.ghWm__tilde__, P.H ],
              color = [ '1' ],
              lorentz = [ L.UUS1 ],
              couplings = {(0,0):C.GC_60})

V_18 = Vertex(name = 'V_18',
              particles = [ P.ghWm, P.ghWm__tilde__, P.a ],
              color = [ '1' ],
              lorentz = [ L.UUV1, L.UUV2 ],
              couplings = {(0,0):C.GC_4,(0,1):C.GC_4})

V_19 = Vertex(name = 'V_19',
              particles = [ P.ghWm, P.ghWm__tilde__, P.Z ],
              color = [ '1' ],
              lorentz = [ L.UUV1, L.UUV2 ],
              couplings = {(0,0):C.GC_36,(0,1):C.GC_36})

V_20 = Vertex(name = 'V_20',
              particles = [ P.ghWm, P.ghZ__tilde__, P.G__plus__ ],
              color = [ '1' ],
              lorentz = [ L.UUS1 ],
              couplings = {(0,0):C.GC_67})

V_21 = Vertex(name = 'V_21',
              particles = [ P.ghWm, P.ghZ__tilde__, P.W__plus__ ],
              color = [ '1' ],
              lorentz = [ L.UUV1, L.UUV2 ],
              couplings = {(0,0):C.GC_35,(0,1):C.GC_35})

V_22 = Vertex(name = 'V_22',
              particles = [ P.ghWp, P.ghA__tilde__, P.G__minus__ ],
              color = [ '1' ],
              lorentz = [ L.UUS1 ],
              couplings = {(0,0):C.GC_63})

V_23 = Vertex(name = 'V_23',
              particles = [ P.ghWp, P.ghA__tilde__, P.W__minus__ ],
              color = [ '1' ],
              lorentz = [ L.UUV1, L.UUV2 ],
              couplings = {(0,0):C.GC_4,(0,1):C.GC_4})

V_24 = Vertex(name = 'V_24',
              particles = [ P.ghWp, P.ghWp__tilde__, P.G0 ],
              color = [ '1' ],
              lorentz = [ L.UUS1 ],
              couplings = {(0,0):C.GC_62})

V_25 = Vertex(name = 'V_25',
              particles = [ P.ghWp, P.ghWp__tilde__, P.H ],
              color = [ '1' ],
              lorentz = [ L.UUS1 ],
              couplings = {(0,0):C.GC_60})

V_26 = Vertex(name = 'V_26',
              particles = [ P.ghWp, P.ghWp__tilde__, P.a ],
              color = [ '1' ],
              lorentz = [ L.UUV1, L.UUV2 ],
              couplings = {(0,0):C.GC_3,(0,1):C.GC_3})

V_27 = Vertex(name = 'V_27',
              particles = [ P.ghWp, P.ghWp__tilde__, P.Z ],
              color = [ '1' ],
              lorentz = [ L.UUV1, L.UUV2 ],
              couplings = {(0,0):C.GC_35,(0,1):C.GC_35})

V_28 = Vertex(name = 'V_28',
              particles = [ P.ghWp, P.ghZ__tilde__, P.G__minus__ ],
              color = [ '1' ],
              lorentz = [ L.UUS1 ],
              couplings = {(0,0):C.GC_66})

V_29 = Vertex(name = 'V_29',
              particles = [ P.ghWp, P.ghZ__tilde__, P.W__minus__ ],
              color = [ '1' ],
              lorentz = [ L.UUV1, L.UUV2 ],
              couplings = {(0,0):C.GC_36,(0,1):C.GC_36})

V_30 = Vertex(name = 'V_30',
              particles = [ P.ghZ, P.ghWm__tilde__, P.G__minus__ ],
              color = [ '1' ],
              lorentz = [ L.UUS1 ],
              couplings = {(0,0):C.GC_68})

V_31 = Vertex(name = 'V_31',
              particles = [ P.ghZ, P.ghWm__tilde__, P.W__minus__ ],
              color = [ '1' ],
              lorentz = [ L.UUV1, L.UUV2 ],
              couplings = {(0,0):C.GC_35,(0,1):C.GC_35})

V_32 = Vertex(name = 'V_32',
              particles = [ P.ghZ, P.ghWp__tilde__, P.G__plus__ ],
              color = [ '1' ],
              lorentz = [ L.UUS1 ],
              couplings = {(0,0):C.GC_65})

V_33 = Vertex(name = 'V_33',
              particles = [ P.ghZ, P.ghWp__tilde__, P.W__plus__ ],
              color = [ '1' ],
              lorentz = [ L.UUV1, L.UUV2 ],
              couplings = {(0,0):C.GC_36,(0,1):C.GC_36})

V_34 = Vertex(name = 'V_34',
              particles = [ P.ghZ, P.ghZ__tilde__, P.H ],
              color = [ '1' ],
              lorentz = [ L.UUS1 ],
              couplings = {(0,0):C.GC_69})

V_35 = Vertex(name = 'V_35',
              particles = [ P.ghG, P.ghG__tilde__, P.g ],
              color = [ 'f(1,2,3)' ],
              lorentz = [ L.UUV1, L.UUV2 ],
              couplings = {(0,0):C.GC_10,(0,1):C.GC_10})

V_36 = Vertex(name = 'V_36',
              particles = [ P.g, P.g, P.g ],
              color = [ 'f(1,2,3)' ],
              lorentz = [ L.VVV1, L.VVV2, L.VVV4, L.VVV6, L.VVV7, L.VVV8 ],
              couplings = {(0,0):C.GC_10,(0,1):C.GC_13,(0,2):C.GC_13,(0,3):C.GC_10,(0,4):C.GC_10,(0,5):C.GC_13})

V_37 = Vertex(name = 'V_37',
              particles = [ P.g, P.g, P.g, P.g ],
              color = [ 'f(-1,1,2)*f(3,4,-1)', 'f(-1,1,3)*f(2,4,-1)', 'f(-1,1,4)*f(2,3,-1)' ],
              lorentz = [ L.VVVV2, L.VVVV3, L.VVVV4 ],
              couplings = {(1,0):C.GC_17,(0,0):C.GC_17,(2,1):C.GC_17,(0,1):C.GC_16,(2,2):C.GC_16,(1,2):C.GC_16})

V_38 = Vertex(name = 'V_38',
              particles = [ P.xglu__tilde__, P.xglu, P.g ],
              color = [ 'f(3,2,1)' ],
              lorentz = [ L.FFV1 ],
              couplings = {(0,0):C.GC_13})

V_39 = Vertex(name = 'V_39',
              particles = [ P.t__tilde__, P.b, P.G__plus__ ],
              color = [ 'Identity(1,2)' ],
              lorentz = [ L.FFS3, L.FFS4 ],
              couplings = {(0,0):C.GC_18,(0,1):C.GC_19})

V_40 = Vertex(name = 'V_40',
              particles = [ P.b__tilde__, P.b, P.G0 ],
              color = [ 'Identity(1,2)' ],
              lorentz = [ L.FFS3, L.FFS4 ],
              couplings = {(0,0):C.GC_71,(0,1):C.GC_73})

V_41 = Vertex(name = 'V_41',
              particles = [ P.b__tilde__, P.b, P.H ],
              color = [ 'Identity(1,2)' ],
              lorentz = [ L.FFS3, L.FFS4 ],
              couplings = {(0,0):C.GC_72,(0,1):C.GC_72})

V_42 = Vertex(name = 'V_42',
              particles = [ P.vt, P.ta__minus__, P.G__plus__ ],
              color = [ '1' ],
              lorentz = [ L.FFS3 ],
              couplings = {(0,0):C.GC_78})

V_43 = Vertex(name = 'V_43',
              particles = [ P.ta__plus__, P.ta__minus__, P.G0 ],
              color = [ '1' ],
              lorentz = [ L.FFS3, L.FFS4 ],
              couplings = {(0,0):C.GC_79,(0,1):C.GC_81})

V_44 = Vertex(name = 'V_44',
              particles = [ P.ta__plus__, P.ta__minus__, P.H ],
              color = [ '1' ],
              lorentz = [ L.FFS3, L.FFS4 ],
              couplings = {(0,0):C.GC_80,(0,1):C.GC_80})

V_45 = Vertex(name = 'V_45',
              particles = [ P.t__tilde__, P.t, P.G0 ],
              color = [ 'Identity(1,2)' ],
              lorentz = [ L.FFS3, L.FFS4 ],
              couplings = {(0,0):C.GC_76,(0,1):C.GC_74})

V_46 = Vertex(name = 'V_46',
              particles = [ P.t__tilde__, P.t, P.H ],
              color = [ 'Identity(1,2)' ],
              lorentz = [ L.FFS3, L.FFS4 ],
              couplings = {(0,0):C.GC_75,(0,1):C.GC_75})

V_47 = Vertex(name = 'V_47',
              particles = [ P.b__tilde__, P.t, P.G__minus__ ],
              color = [ 'Identity(1,2)' ],
              lorentz = [ L.FFS3, L.FFS4 ],
              couplings = {(0,0):C.GC_20,(0,1):C.GC_21})

V_48 = Vertex(name = 'V_48',
              particles = [ P.xglu__tilde__, P.xglu, P.sig8p ],
              color = [ 'f(3,2,1)' ],
              lorentz = [ L.FFS1 ],
              couplings = {(0,0):C.GC_11})

V_49 = Vertex(name = 'V_49',
              particles = [ P.g, P.sig8p, P.sig8p ],
              color = [ 'f(1,2,3)' ],
              lorentz = [ L.VSS1, L.VSS3 ],
              couplings = {(0,0):C.GC_13,(0,1):C.GC_10})

V_50 = Vertex(name = 'V_50',
              particles = [ P.g, P.g, P.sig8p, P.sig8p ],
              color = [ 'f(-1,1,3)*f(2,4,-1)', 'f(-1,1,4)*f(2,3,-1)' ],
              lorentz = [ L.VVSS1 ],
              couplings = {(1,0):C.GC_17,(0,0):C.GC_17})

V_51 = Vertex(name = 'V_51',
              particles = [ P.sig8p, P.sig8p, P.sig8s, P.sig8s ],
              color = [ 'f(-1,1,3)*f(2,4,-1)', 'f(-1,1,4)*f(2,3,-1)' ],
              lorentz = [ L.SSSS1 ],
              couplings = {(1,0):C.GC_16,(0,0):C.GC_16})

V_52 = Vertex(name = 'V_52',
              particles = [ P.xglu__tilde__, P.xglu, P.sig8s ],
              color = [ 'f(3,2,1)' ],
              lorentz = [ L.FFS2 ],
              couplings = {(0,0):C.GC_10})

V_53 = Vertex(name = 'V_53',
              particles = [ P.g, P.sig8s, P.sig8s ],
              color = [ 'f(1,2,3)' ],
              lorentz = [ L.VSS1, L.VSS3 ],
              couplings = {(0,0):C.GC_13,(0,1):C.GC_10})

V_54 = Vertex(name = 'V_54',
              particles = [ P.g, P.g, P.sig8s, P.sig8s ],
              color = [ 'f(-1,1,3)*f(2,4,-1)', 'f(-1,1,4)*f(2,3,-1)' ],
              lorentz = [ L.VVSS1 ],
              couplings = {(1,0):C.GC_17,(0,0):C.GC_17})

V_55 = Vertex(name = 'V_55',
              particles = [ P.xglu, P.d, P.sdl__tilde__ ],
              color = [ 'T(1,2,3)' ],
              lorentz = [ L.FFS4 ],
              couplings = {(0,0):C.GC_14})

V_56 = Vertex(name = 'V_56',
              particles = [ P.xglu, P.s, P.ssl__tilde__ ],
              color = [ 'T(1,2,3)' ],
              lorentz = [ L.FFS4 ],
              couplings = {(0,0):C.GC_14})

V_57 = Vertex(name = 'V_57',
              particles = [ P.xglu, P.b, P.sbl__tilde__ ],
              color = [ 'T(1,2,3)' ],
              lorentz = [ L.FFS4 ],
              couplings = {(0,0):C.GC_14})

V_58 = Vertex(name = 'V_58',
              particles = [ P.xglu__tilde__, P.d, P.sdr__tilde__ ],
              color = [ 'T(1,2,3)' ],
              lorentz = [ L.FFS3 ],
              couplings = {(0,0):C.GC_15})

V_59 = Vertex(name = 'V_59',
              particles = [ P.xglu__tilde__, P.s, P.ssr__tilde__ ],
              color = [ 'T(1,2,3)' ],
              lorentz = [ L.FFS3 ],
              couplings = {(0,0):C.GC_15})

V_60 = Vertex(name = 'V_60',
              particles = [ P.xglu__tilde__, P.b, P.sbr__tilde__ ],
              color = [ 'T(1,2,3)' ],
              lorentz = [ L.FFS3 ],
              couplings = {(0,0):C.GC_15})

V_61 = Vertex(name = 'V_61',
              particles = [ P.xglu, P.u, P.sul__tilde__ ],
              color = [ 'T(1,2,3)' ],
              lorentz = [ L.FFS4 ],
              couplings = {(0,0):C.GC_14})

V_62 = Vertex(name = 'V_62',
              particles = [ P.xglu, P.c, P.scl__tilde__ ],
              color = [ 'T(1,2,3)' ],
              lorentz = [ L.FFS4 ],
              couplings = {(0,0):C.GC_14})

V_63 = Vertex(name = 'V_63',
              particles = [ P.xglu, P.t, P.stl__tilde__ ],
              color = [ 'T(1,2,3)' ],
              lorentz = [ L.FFS4 ],
              couplings = {(0,0):C.GC_14})

V_64 = Vertex(name = 'V_64',
              particles = [ P.xglu__tilde__, P.u, P.sur__tilde__ ],
              color = [ 'T(1,2,3)' ],
              lorentz = [ L.FFS3 ],
              couplings = {(0,0):C.GC_15})

V_65 = Vertex(name = 'V_65',
              particles = [ P.xglu__tilde__, P.c, P.scr__tilde__ ],
              color = [ 'T(1,2,3)' ],
              lorentz = [ L.FFS3 ],
              couplings = {(0,0):C.GC_15})

V_66 = Vertex(name = 'V_66',
              particles = [ P.xglu__tilde__, P.t, P.str__tilde__ ],
              color = [ 'T(1,2,3)' ],
              lorentz = [ L.FFS3 ],
              couplings = {(0,0):C.GC_15})

V_67 = Vertex(name = 'V_67',
              particles = [ P.xglu__tilde__, P.d__tilde__, P.sdl ],
              color = [ 'T(1,3,2)' ],
              lorentz = [ L.FFS3 ],
              couplings = {(0,0):C.GC_14})

V_68 = Vertex(name = 'V_68',
              particles = [ P.xglu__tilde__, P.s__tilde__, P.ssl ],
              color = [ 'T(1,3,2)' ],
              lorentz = [ L.FFS3 ],
              couplings = {(0,0):C.GC_14})

V_69 = Vertex(name = 'V_69',
              particles = [ P.xglu__tilde__, P.b__tilde__, P.sbl ],
              color = [ 'T(1,3,2)' ],
              lorentz = [ L.FFS3 ],
              couplings = {(0,0):C.GC_14})

V_70 = Vertex(name = 'V_70',
              particles = [ P.d__tilde__, P.xglu, P.sdr ],
              color = [ 'T(2,3,1)' ],
              lorentz = [ L.FFS4 ],
              couplings = {(0,0):C.GC_15})

V_71 = Vertex(name = 'V_71',
              particles = [ P.s__tilde__, P.xglu, P.ssr ],
              color = [ 'T(2,3,1)' ],
              lorentz = [ L.FFS4 ],
              couplings = {(0,0):C.GC_15})

V_72 = Vertex(name = 'V_72',
              particles = [ P.b__tilde__, P.xglu, P.sbr ],
              color = [ 'T(2,3,1)' ],
              lorentz = [ L.FFS4 ],
              couplings = {(0,0):C.GC_15})

V_73 = Vertex(name = 'V_73',
              particles = [ P.xglu__tilde__, P.u__tilde__, P.sul ],
              color = [ 'T(1,3,2)' ],
              lorentz = [ L.FFS3 ],
              couplings = {(0,0):C.GC_14})

V_74 = Vertex(name = 'V_74',
              particles = [ P.xglu__tilde__, P.c__tilde__, P.scl ],
              color = [ 'T(1,3,2)' ],
              lorentz = [ L.FFS3 ],
              couplings = {(0,0):C.GC_14})

V_75 = Vertex(name = 'V_75',
              particles = [ P.xglu__tilde__, P.t__tilde__, P.stl ],
              color = [ 'T(1,3,2)' ],
              lorentz = [ L.FFS3 ],
              couplings = {(0,0):C.GC_14})

V_76 = Vertex(name = 'V_76',
              particles = [ P.u__tilde__, P.xglu, P.sur ],
              color = [ 'T(2,3,1)' ],
              lorentz = [ L.FFS4 ],
              couplings = {(0,0):C.GC_15})

V_77 = Vertex(name = 'V_77',
              particles = [ P.c__tilde__, P.xglu, P.scr ],
              color = [ 'T(2,3,1)' ],
              lorentz = [ L.FFS4 ],
              couplings = {(0,0):C.GC_15})

V_78 = Vertex(name = 'V_78',
              particles = [ P.t__tilde__, P.xglu, P.str ],
              color = [ 'T(2,3,1)' ],
              lorentz = [ L.FFS4 ],
              couplings = {(0,0):C.GC_15})

V_79 = Vertex(name = 'V_79',
              particles = [ P.sdl__tilde__, P.sdl, P.sig8s ],
              color = [ 'T(3,2,1)' ],
              lorentz = [ L.SSS1 ],
              couplings = {(0,0):C.GC_25})

V_80 = Vertex(name = 'V_80',
              particles = [ P.sig8s, P.ssl__tilde__, P.ssl ],
              color = [ 'T(1,3,2)' ],
              lorentz = [ L.SSS1 ],
              couplings = {(0,0):C.GC_25})

V_81 = Vertex(name = 'V_81',
              particles = [ P.sbl__tilde__, P.sbl, P.sig8s ],
              color = [ 'T(3,2,1)' ],
              lorentz = [ L.SSS1 ],
              couplings = {(0,0):C.GC_25})

V_82 = Vertex(name = 'V_82',
              particles = [ P.sdl__tilde__, P.sdl, P.sig8p, P.sig8s ],
              color = [ 'f(-1,3,4)*T(-1,2,1)' ],
              lorentz = [ L.SSSS1 ],
              couplings = {(0,0):C.GC_17})

V_83 = Vertex(name = 'V_83',
              particles = [ P.sig8p, P.sig8s, P.ssl__tilde__, P.ssl ],
              color = [ 'f(-1,1,2)*T(-1,4,3)' ],
              lorentz = [ L.SSSS1 ],
              couplings = {(0,0):C.GC_17})

V_84 = Vertex(name = 'V_84',
              particles = [ P.sbl__tilde__, P.sbl, P.sig8p, P.sig8s ],
              color = [ 'f(-1,3,4)*T(-1,2,1)' ],
              lorentz = [ L.SSSS1 ],
              couplings = {(0,0):C.GC_17})

V_85 = Vertex(name = 'V_85',
              particles = [ P.sdr__tilde__, P.sdr, P.sig8s ],
              color = [ 'T(3,2,1)' ],
              lorentz = [ L.SSS1 ],
              couplings = {(0,0):C.GC_26})

V_86 = Vertex(name = 'V_86',
              particles = [ P.sig8s, P.ssr__tilde__, P.ssr ],
              color = [ 'T(1,3,2)' ],
              lorentz = [ L.SSS1 ],
              couplings = {(0,0):C.GC_26})

V_87 = Vertex(name = 'V_87',
              particles = [ P.sbr__tilde__, P.sbr, P.sig8s ],
              color = [ 'T(3,2,1)' ],
              lorentz = [ L.SSS1 ],
              couplings = {(0,0):C.GC_26})

V_88 = Vertex(name = 'V_88',
              particles = [ P.sdr__tilde__, P.sdr, P.sig8p, P.sig8s ],
              color = [ 'f(-1,3,4)*T(-1,2,1)' ],
              lorentz = [ L.SSSS1 ],
              couplings = {(0,0):C.GC_16})

V_89 = Vertex(name = 'V_89',
              particles = [ P.sig8p, P.sig8s, P.ssr__tilde__, P.ssr ],
              color = [ 'f(-1,1,2)*T(-1,4,3)' ],
              lorentz = [ L.SSSS1 ],
              couplings = {(0,0):C.GC_16})

V_90 = Vertex(name = 'V_90',
              particles = [ P.sbr__tilde__, P.sbr, P.sig8p, P.sig8s ],
              color = [ 'f(-1,3,4)*T(-1,2,1)' ],
              lorentz = [ L.SSSS1 ],
              couplings = {(0,0):C.GC_16})

V_91 = Vertex(name = 'V_91',
              particles = [ P.sig8s, P.sul__tilde__, P.sul ],
              color = [ 'T(1,3,2)' ],
              lorentz = [ L.SSS1 ],
              couplings = {(0,0):C.GC_25})

V_92 = Vertex(name = 'V_92',
              particles = [ P.scl__tilde__, P.scl, P.sig8s ],
              color = [ 'T(3,2,1)' ],
              lorentz = [ L.SSS1 ],
              couplings = {(0,0):C.GC_25})

V_93 = Vertex(name = 'V_93',
              particles = [ P.sig8s, P.stl__tilde__, P.stl ],
              color = [ 'T(1,3,2)' ],
              lorentz = [ L.SSS1 ],
              couplings = {(0,0):C.GC_25})

V_94 = Vertex(name = 'V_94',
              particles = [ P.sig8p, P.sig8s, P.sul__tilde__, P.sul ],
              color = [ 'f(-1,1,2)*T(-1,4,3)' ],
              lorentz = [ L.SSSS1 ],
              couplings = {(0,0):C.GC_17})

V_95 = Vertex(name = 'V_95',
              particles = [ P.scl__tilde__, P.scl, P.sig8p, P.sig8s ],
              color = [ 'f(-1,3,4)*T(-1,2,1)' ],
              lorentz = [ L.SSSS1 ],
              couplings = {(0,0):C.GC_17})

V_96 = Vertex(name = 'V_96',
              particles = [ P.sig8p, P.sig8s, P.stl__tilde__, P.stl ],
              color = [ 'f(-1,1,2)*T(-1,4,3)' ],
              lorentz = [ L.SSSS1 ],
              couplings = {(0,0):C.GC_17})

V_97 = Vertex(name = 'V_97',
              particles = [ P.sig8s, P.sur__tilde__, P.sur ],
              color = [ 'T(1,3,2)' ],
              lorentz = [ L.SSS1 ],
              couplings = {(0,0):C.GC_26})

V_98 = Vertex(name = 'V_98',
              particles = [ P.scr__tilde__, P.scr, P.sig8s ],
              color = [ 'T(3,2,1)' ],
              lorentz = [ L.SSS1 ],
              couplings = {(0,0):C.GC_26})

V_99 = Vertex(name = 'V_99',
              particles = [ P.sig8s, P.str__tilde__, P.str ],
              color = [ 'T(1,3,2)' ],
              lorentz = [ L.SSS1 ],
              couplings = {(0,0):C.GC_26})

V_100 = Vertex(name = 'V_100',
               particles = [ P.sig8p, P.sig8s, P.sur__tilde__, P.sur ],
               color = [ 'f(-1,1,2)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_101 = Vertex(name = 'V_101',
               particles = [ P.scr__tilde__, P.scr, P.sig8p, P.sig8s ],
               color = [ 'f(-1,3,4)*T(-1,2,1)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_102 = Vertex(name = 'V_102',
               particles = [ P.sig8p, P.sig8s, P.str__tilde__, P.str ],
               color = [ 'f(-1,1,2)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_103 = Vertex(name = 'V_103',
               particles = [ P.sdl__tilde__, P.sdl__tilde__, P.sdl, P.sdl ],
               color = [ 'T(-1,3,1)*T(-1,4,2)', 'T(-1,3,2)*T(-1,4,1)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(1,0):C.GC_16,(0,0):C.GC_16})

V_104 = Vertex(name = 'V_104',
               particles = [ P.sdl__tilde__, P.sdl, P.ssl__tilde__, P.ssl ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_105 = Vertex(name = 'V_105',
               particles = [ P.sbl__tilde__, P.sbl, P.sdl__tilde__, P.sdl ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_106 = Vertex(name = 'V_106',
               particles = [ P.ssl__tilde__, P.ssl__tilde__, P.ssl, P.ssl ],
               color = [ 'T(-1,3,1)*T(-1,4,2)', 'T(-1,3,2)*T(-1,4,1)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(1,0):C.GC_16,(0,0):C.GC_16})

V_107 = Vertex(name = 'V_107',
               particles = [ P.sbl__tilde__, P.sbl, P.ssl__tilde__, P.ssl ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_108 = Vertex(name = 'V_108',
               particles = [ P.sbl__tilde__, P.sbl__tilde__, P.sbl, P.sbl ],
               color = [ 'T(-1,3,1)*T(-1,4,2)', 'T(-1,3,2)*T(-1,4,1)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(1,0):C.GC_16,(0,0):C.GC_16})

V_109 = Vertex(name = 'V_109',
               particles = [ P.sdl__tilde__, P.sdl, P.sdr__tilde__, P.sdr ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_110 = Vertex(name = 'V_110',
               particles = [ P.sdl__tilde__, P.sdl, P.ssr__tilde__, P.ssr ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_111 = Vertex(name = 'V_111',
               particles = [ P.sbr__tilde__, P.sbr, P.sdl__tilde__, P.sdl ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_112 = Vertex(name = 'V_112',
               particles = [ P.sdr__tilde__, P.sdr, P.ssl__tilde__, P.ssl ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_113 = Vertex(name = 'V_113',
               particles = [ P.ssl__tilde__, P.ssl, P.ssr__tilde__, P.ssr ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_114 = Vertex(name = 'V_114',
               particles = [ P.sbr__tilde__, P.sbr, P.ssl__tilde__, P.ssl ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_115 = Vertex(name = 'V_115',
               particles = [ P.sbl__tilde__, P.sbl, P.sdr__tilde__, P.sdr ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_116 = Vertex(name = 'V_116',
               particles = [ P.sbl__tilde__, P.sbl, P.ssr__tilde__, P.ssr ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_117 = Vertex(name = 'V_117',
               particles = [ P.sbl__tilde__, P.sbl, P.sbr__tilde__, P.sbr ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_118 = Vertex(name = 'V_118',
               particles = [ P.sdr__tilde__, P.sdr__tilde__, P.sdr, P.sdr ],
               color = [ 'T(-1,3,1)*T(-1,4,2)', 'T(-1,3,2)*T(-1,4,1)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(1,0):C.GC_16,(0,0):C.GC_16})

V_119 = Vertex(name = 'V_119',
               particles = [ P.sdr__tilde__, P.sdr, P.ssr__tilde__, P.ssr ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_120 = Vertex(name = 'V_120',
               particles = [ P.sbr__tilde__, P.sbr, P.sdr__tilde__, P.sdr ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_121 = Vertex(name = 'V_121',
               particles = [ P.ssr__tilde__, P.ssr__tilde__, P.ssr, P.ssr ],
               color = [ 'T(-1,3,1)*T(-1,4,2)', 'T(-1,3,2)*T(-1,4,1)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(1,0):C.GC_16,(0,0):C.GC_16})

V_122 = Vertex(name = 'V_122',
               particles = [ P.sbr__tilde__, P.sbr, P.ssr__tilde__, P.ssr ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_123 = Vertex(name = 'V_123',
               particles = [ P.sbr__tilde__, P.sbr__tilde__, P.sbr, P.sbr ],
               color = [ 'T(-1,3,1)*T(-1,4,2)', 'T(-1,3,2)*T(-1,4,1)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(1,0):C.GC_16,(0,0):C.GC_16})

V_124 = Vertex(name = 'V_124',
               particles = [ P.sdl__tilde__, P.sdl, P.sul__tilde__, P.sul ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_125 = Vertex(name = 'V_125',
               particles = [ P.scl__tilde__, P.scl, P.sdl__tilde__, P.sdl ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_126 = Vertex(name = 'V_126',
               particles = [ P.sdl__tilde__, P.sdl, P.stl__tilde__, P.stl ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_127 = Vertex(name = 'V_127',
               particles = [ P.ssl__tilde__, P.ssl, P.sul__tilde__, P.sul ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_128 = Vertex(name = 'V_128',
               particles = [ P.scl__tilde__, P.scl, P.ssl__tilde__, P.ssl ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_129 = Vertex(name = 'V_129',
               particles = [ P.ssl__tilde__, P.ssl, P.stl__tilde__, P.stl ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_130 = Vertex(name = 'V_130',
               particles = [ P.sbl__tilde__, P.sbl, P.sul__tilde__, P.sul ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_131 = Vertex(name = 'V_131',
               particles = [ P.sbl__tilde__, P.sbl, P.scl__tilde__, P.scl ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_132 = Vertex(name = 'V_132',
               particles = [ P.sbl__tilde__, P.sbl, P.stl__tilde__, P.stl ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_133 = Vertex(name = 'V_133',
               particles = [ P.sdr__tilde__, P.sdr, P.sul__tilde__, P.sul ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_134 = Vertex(name = 'V_134',
               particles = [ P.scl__tilde__, P.scl, P.sdr__tilde__, P.sdr ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_135 = Vertex(name = 'V_135',
               particles = [ P.sdr__tilde__, P.sdr, P.stl__tilde__, P.stl ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_136 = Vertex(name = 'V_136',
               particles = [ P.ssr__tilde__, P.ssr, P.sul__tilde__, P.sul ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_137 = Vertex(name = 'V_137',
               particles = [ P.scl__tilde__, P.scl, P.ssr__tilde__, P.ssr ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_138 = Vertex(name = 'V_138',
               particles = [ P.ssr__tilde__, P.ssr, P.stl__tilde__, P.stl ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_139 = Vertex(name = 'V_139',
               particles = [ P.sbr__tilde__, P.sbr, P.sul__tilde__, P.sul ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_140 = Vertex(name = 'V_140',
               particles = [ P.sbr__tilde__, P.sbr, P.scl__tilde__, P.scl ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_141 = Vertex(name = 'V_141',
               particles = [ P.sbr__tilde__, P.sbr, P.stl__tilde__, P.stl ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_142 = Vertex(name = 'V_142',
               particles = [ P.sul__tilde__, P.sul__tilde__, P.sul, P.sul ],
               color = [ 'T(-1,3,1)*T(-1,4,2)', 'T(-1,3,2)*T(-1,4,1)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(1,0):C.GC_16,(0,0):C.GC_16})

V_143 = Vertex(name = 'V_143',
               particles = [ P.scl__tilde__, P.scl, P.sul__tilde__, P.sul ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_144 = Vertex(name = 'V_144',
               particles = [ P.stl__tilde__, P.stl, P.sul__tilde__, P.sul ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_145 = Vertex(name = 'V_145',
               particles = [ P.scl__tilde__, P.scl__tilde__, P.scl, P.scl ],
               color = [ 'T(-1,3,1)*T(-1,4,2)', 'T(-1,3,2)*T(-1,4,1)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(1,0):C.GC_16,(0,0):C.GC_16})

V_146 = Vertex(name = 'V_146',
               particles = [ P.scl__tilde__, P.scl, P.stl__tilde__, P.stl ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_147 = Vertex(name = 'V_147',
               particles = [ P.stl__tilde__, P.stl__tilde__, P.stl, P.stl ],
               color = [ 'T(-1,3,1)*T(-1,4,2)', 'T(-1,3,2)*T(-1,4,1)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(1,0):C.GC_16,(0,0):C.GC_16})

V_148 = Vertex(name = 'V_148',
               particles = [ P.sdl__tilde__, P.sdl, P.sur__tilde__, P.sur ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_149 = Vertex(name = 'V_149',
               particles = [ P.scr__tilde__, P.scr, P.sdl__tilde__, P.sdl ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_150 = Vertex(name = 'V_150',
               particles = [ P.sdl__tilde__, P.sdl, P.str__tilde__, P.str ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_151 = Vertex(name = 'V_151',
               particles = [ P.ssl__tilde__, P.ssl, P.sur__tilde__, P.sur ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_152 = Vertex(name = 'V_152',
               particles = [ P.scr__tilde__, P.scr, P.ssl__tilde__, P.ssl ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_153 = Vertex(name = 'V_153',
               particles = [ P.ssl__tilde__, P.ssl, P.str__tilde__, P.str ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_154 = Vertex(name = 'V_154',
               particles = [ P.sbl__tilde__, P.sbl, P.sur__tilde__, P.sur ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_155 = Vertex(name = 'V_155',
               particles = [ P.sbl__tilde__, P.sbl, P.scr__tilde__, P.scr ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_156 = Vertex(name = 'V_156',
               particles = [ P.sbl__tilde__, P.sbl, P.str__tilde__, P.str ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_157 = Vertex(name = 'V_157',
               particles = [ P.sdr__tilde__, P.sdr, P.sur__tilde__, P.sur ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_158 = Vertex(name = 'V_158',
               particles = [ P.scr__tilde__, P.scr, P.sdr__tilde__, P.sdr ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_159 = Vertex(name = 'V_159',
               particles = [ P.sdr__tilde__, P.sdr, P.str__tilde__, P.str ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_160 = Vertex(name = 'V_160',
               particles = [ P.ssr__tilde__, P.ssr, P.sur__tilde__, P.sur ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_161 = Vertex(name = 'V_161',
               particles = [ P.scr__tilde__, P.scr, P.ssr__tilde__, P.ssr ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_162 = Vertex(name = 'V_162',
               particles = [ P.ssr__tilde__, P.ssr, P.str__tilde__, P.str ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_163 = Vertex(name = 'V_163',
               particles = [ P.sbr__tilde__, P.sbr, P.sur__tilde__, P.sur ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_164 = Vertex(name = 'V_164',
               particles = [ P.sbr__tilde__, P.sbr, P.scr__tilde__, P.scr ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_165 = Vertex(name = 'V_165',
               particles = [ P.sbr__tilde__, P.sbr, P.str__tilde__, P.str ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_166 = Vertex(name = 'V_166',
               particles = [ P.sul__tilde__, P.sul, P.sur__tilde__, P.sur ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_167 = Vertex(name = 'V_167',
               particles = [ P.scr__tilde__, P.scr, P.sul__tilde__, P.sul ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_168 = Vertex(name = 'V_168',
               particles = [ P.str__tilde__, P.str, P.sul__tilde__, P.sul ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_169 = Vertex(name = 'V_169',
               particles = [ P.scl__tilde__, P.scl, P.sur__tilde__, P.sur ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_170 = Vertex(name = 'V_170',
               particles = [ P.scl__tilde__, P.scl, P.scr__tilde__, P.scr ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_171 = Vertex(name = 'V_171',
               particles = [ P.scl__tilde__, P.scl, P.str__tilde__, P.str ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_172 = Vertex(name = 'V_172',
               particles = [ P.stl__tilde__, P.stl, P.sur__tilde__, P.sur ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_173 = Vertex(name = 'V_173',
               particles = [ P.scr__tilde__, P.scr, P.stl__tilde__, P.stl ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_174 = Vertex(name = 'V_174',
               particles = [ P.stl__tilde__, P.stl, P.str__tilde__, P.str ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_17})

V_175 = Vertex(name = 'V_175',
               particles = [ P.sur__tilde__, P.sur__tilde__, P.sur, P.sur ],
               color = [ 'T(-1,3,1)*T(-1,4,2)', 'T(-1,3,2)*T(-1,4,1)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(1,0):C.GC_16,(0,0):C.GC_16})

V_176 = Vertex(name = 'V_176',
               particles = [ P.scr__tilde__, P.scr, P.sur__tilde__, P.sur ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_177 = Vertex(name = 'V_177',
               particles = [ P.str__tilde__, P.str, P.sur__tilde__, P.sur ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_178 = Vertex(name = 'V_178',
               particles = [ P.scr__tilde__, P.scr__tilde__, P.scr, P.scr ],
               color = [ 'T(-1,3,1)*T(-1,4,2)', 'T(-1,3,2)*T(-1,4,1)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(1,0):C.GC_16,(0,0):C.GC_16})

V_179 = Vertex(name = 'V_179',
               particles = [ P.scr__tilde__, P.scr, P.str__tilde__, P.str ],
               color = [ 'T(-1,2,1)*T(-1,4,3)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(0,0):C.GC_16})

V_180 = Vertex(name = 'V_180',
               particles = [ P.str__tilde__, P.str__tilde__, P.str, P.str ],
               color = [ 'T(-1,3,1)*T(-1,4,2)', 'T(-1,3,2)*T(-1,4,1)' ],
               lorentz = [ L.SSSS1 ],
               couplings = {(1,0):C.GC_16,(0,0):C.GC_16})

V_181 = Vertex(name = 'V_181',
               particles = [ P.g, P.sul__tilde__, P.sul ],
               color = [ 'T(1,3,2)' ],
               lorentz = [ L.VSS2 ],
               couplings = {(0,0):C.GC_11})

V_182 = Vertex(name = 'V_182',
               particles = [ P.g, P.scl__tilde__, P.scl ],
               color = [ 'T(1,3,2)' ],
               lorentz = [ L.VSS2 ],
               couplings = {(0,0):C.GC_11})

V_183 = Vertex(name = 'V_183',
               particles = [ P.g, P.stl__tilde__, P.stl ],
               color = [ 'T(1,3,2)' ],
               lorentz = [ L.VSS2 ],
               couplings = {(0,0):C.GC_11})

V_184 = Vertex(name = 'V_184',
               particles = [ P.g, P.g, P.sul__tilde__, P.sul ],
               color = [ 'T(1,-1,3)*T(2,4,-1)', 'T(1,4,-1)*T(2,-1,3)' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(1,0):C.GC_17,(0,0):C.GC_17})

V_185 = Vertex(name = 'V_185',
               particles = [ P.g, P.g, P.scl__tilde__, P.scl ],
               color = [ 'T(1,-1,3)*T(2,4,-1)', 'T(1,4,-1)*T(2,-1,3)' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(1,0):C.GC_17,(0,0):C.GC_17})

V_186 = Vertex(name = 'V_186',
               particles = [ P.g, P.g, P.stl__tilde__, P.stl ],
               color = [ 'T(1,-1,3)*T(2,4,-1)', 'T(1,4,-1)*T(2,-1,3)' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(1,0):C.GC_17,(0,0):C.GC_17})

V_187 = Vertex(name = 'V_187',
               particles = [ P.g, P.sur__tilde__, P.sur ],
               color = [ 'T(1,3,2)' ],
               lorentz = [ L.VSS2 ],
               couplings = {(0,0):C.GC_11})

V_188 = Vertex(name = 'V_188',
               particles = [ P.g, P.scr__tilde__, P.scr ],
               color = [ 'T(1,3,2)' ],
               lorentz = [ L.VSS2 ],
               couplings = {(0,0):C.GC_11})

V_189 = Vertex(name = 'V_189',
               particles = [ P.g, P.str__tilde__, P.str ],
               color = [ 'T(1,3,2)' ],
               lorentz = [ L.VSS2 ],
               couplings = {(0,0):C.GC_11})

V_190 = Vertex(name = 'V_190',
               particles = [ P.g, P.g, P.sur__tilde__, P.sur ],
               color = [ 'T(1,-1,3)*T(2,4,-1)', 'T(1,4,-1)*T(2,-1,3)' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(1,0):C.GC_17,(0,0):C.GC_17})

V_191 = Vertex(name = 'V_191',
               particles = [ P.g, P.g, P.scr__tilde__, P.scr ],
               color = [ 'T(1,-1,3)*T(2,4,-1)', 'T(1,4,-1)*T(2,-1,3)' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(1,0):C.GC_17,(0,0):C.GC_17})

V_192 = Vertex(name = 'V_192',
               particles = [ P.g, P.g, P.str__tilde__, P.str ],
               color = [ 'T(1,-1,3)*T(2,4,-1)', 'T(1,4,-1)*T(2,-1,3)' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(1,0):C.GC_17,(0,0):C.GC_17})

V_193 = Vertex(name = 'V_193',
               particles = [ P.g, P.sdl__tilde__, P.sdl ],
               color = [ 'T(1,3,2)' ],
               lorentz = [ L.VSS2 ],
               couplings = {(0,0):C.GC_11})

V_194 = Vertex(name = 'V_194',
               particles = [ P.g, P.ssl__tilde__, P.ssl ],
               color = [ 'T(1,3,2)' ],
               lorentz = [ L.VSS2 ],
               couplings = {(0,0):C.GC_11})

V_195 = Vertex(name = 'V_195',
               particles = [ P.g, P.sbl__tilde__, P.sbl ],
               color = [ 'T(1,3,2)' ],
               lorentz = [ L.VSS2 ],
               couplings = {(0,0):C.GC_11})

V_196 = Vertex(name = 'V_196',
               particles = [ P.g, P.g, P.sdl__tilde__, P.sdl ],
               color = [ 'T(1,-1,3)*T(2,4,-1)', 'T(1,4,-1)*T(2,-1,3)' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(1,0):C.GC_17,(0,0):C.GC_17})

V_197 = Vertex(name = 'V_197',
               particles = [ P.g, P.g, P.ssl__tilde__, P.ssl ],
               color = [ 'T(1,-1,3)*T(2,4,-1)', 'T(1,4,-1)*T(2,-1,3)' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(1,0):C.GC_17,(0,0):C.GC_17})

V_198 = Vertex(name = 'V_198',
               particles = [ P.g, P.g, P.sbl__tilde__, P.sbl ],
               color = [ 'T(1,-1,3)*T(2,4,-1)', 'T(1,4,-1)*T(2,-1,3)' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(1,0):C.GC_17,(0,0):C.GC_17})

V_199 = Vertex(name = 'V_199',
               particles = [ P.g, P.sdr__tilde__, P.sdr ],
               color = [ 'T(1,3,2)' ],
               lorentz = [ L.VSS2 ],
               couplings = {(0,0):C.GC_11})

V_200 = Vertex(name = 'V_200',
               particles = [ P.g, P.ssr__tilde__, P.ssr ],
               color = [ 'T(1,3,2)' ],
               lorentz = [ L.VSS2 ],
               couplings = {(0,0):C.GC_11})

V_201 = Vertex(name = 'V_201',
               particles = [ P.g, P.sbr__tilde__, P.sbr ],
               color = [ 'T(1,3,2)' ],
               lorentz = [ L.VSS2 ],
               couplings = {(0,0):C.GC_11})

V_202 = Vertex(name = 'V_202',
               particles = [ P.g, P.g, P.sdr__tilde__, P.sdr ],
               color = [ 'T(1,-1,3)*T(2,4,-1)', 'T(1,4,-1)*T(2,-1,3)' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(1,0):C.GC_17,(0,0):C.GC_17})

V_203 = Vertex(name = 'V_203',
               particles = [ P.g, P.g, P.ssr__tilde__, P.ssr ],
               color = [ 'T(1,-1,3)*T(2,4,-1)', 'T(1,4,-1)*T(2,-1,3)' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(1,0):C.GC_17,(0,0):C.GC_17})

V_204 = Vertex(name = 'V_204',
               particles = [ P.g, P.g, P.sbr__tilde__, P.sbr ],
               color = [ 'T(1,-1,3)*T(2,4,-1)', 'T(1,4,-1)*T(2,-1,3)' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(1,0):C.GC_17,(0,0):C.GC_17})

V_205 = Vertex(name = 'V_205',
               particles = [ P.a, P.W__minus__, P.G0, P.G__plus__ ],
               color = [ '1' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(0,0):C.GC_38})

V_206 = Vertex(name = 'V_206',
               particles = [ P.a, P.W__minus__, P.G__plus__, P.H ],
               color = [ '1' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(0,0):C.GC_37})

V_207 = Vertex(name = 'V_207',
               particles = [ P.a, P.W__minus__, P.G__plus__ ],
               color = [ '1' ],
               lorentz = [ L.VVS1 ],
               couplings = {(0,0):C.GC_63})

V_208 = Vertex(name = 'V_208',
               particles = [ P.W__minus__, P.G0, P.G__plus__ ],
               color = [ '1' ],
               lorentz = [ L.VSS2 ],
               couplings = {(0,0):C.GC_33})

V_209 = Vertex(name = 'V_209',
               particles = [ P.W__minus__, P.G__plus__, P.H ],
               color = [ '1' ],
               lorentz = [ L.VSS2 ],
               couplings = {(0,0):C.GC_31})

V_210 = Vertex(name = 'V_210',
               particles = [ P.a, P.W__minus__, P.W__plus__ ],
               color = [ '1' ],
               lorentz = [ L.VVV9 ],
               couplings = {(0,0):C.GC_4})

V_211 = Vertex(name = 'V_211',
               particles = [ P.a, P.W__plus__, P.G0, P.G__minus__ ],
               color = [ '1' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(0,0):C.GC_38})

V_212 = Vertex(name = 'V_212',
               particles = [ P.a, P.W__plus__, P.G__minus__, P.H ],
               color = [ '1' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(0,0):C.GC_39})

V_213 = Vertex(name = 'V_213',
               particles = [ P.a, P.W__plus__, P.G__minus__ ],
               color = [ '1' ],
               lorentz = [ L.VVS1 ],
               couplings = {(0,0):C.GC_64})

V_214 = Vertex(name = 'V_214',
               particles = [ P.W__plus__, P.G0, P.G__minus__ ],
               color = [ '1' ],
               lorentz = [ L.VSS2 ],
               couplings = {(0,0):C.GC_32})

V_215 = Vertex(name = 'V_215',
               particles = [ P.W__plus__, P.G__minus__, P.H ],
               color = [ '1' ],
               lorentz = [ L.VSS2 ],
               couplings = {(0,0):C.GC_31})

V_216 = Vertex(name = 'V_216',
               particles = [ P.W__minus__, P.W__plus__, P.G0, P.G0 ],
               color = [ '1' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(0,0):C.GC_27})

V_217 = Vertex(name = 'V_217',
               particles = [ P.W__minus__, P.W__plus__, P.G__minus__, P.G__plus__ ],
               color = [ '1' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(0,0):C.GC_27})

V_218 = Vertex(name = 'V_218',
               particles = [ P.W__minus__, P.W__plus__, P.H, P.H ],
               color = [ '1' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(0,0):C.GC_27})

V_219 = Vertex(name = 'V_219',
               particles = [ P.W__minus__, P.W__plus__, P.H ],
               color = [ '1' ],
               lorentz = [ L.VVS1 ],
               couplings = {(0,0):C.GC_61})

V_220 = Vertex(name = 'V_220',
               particles = [ P.a, P.a, P.W__minus__, P.W__plus__ ],
               color = [ '1' ],
               lorentz = [ L.VVVV5 ],
               couplings = {(0,0):C.GC_5})

V_221 = Vertex(name = 'V_221',
               particles = [ P.W__minus__, P.W__plus__, P.Z ],
               color = [ '1' ],
               lorentz = [ L.VVV9 ],
               couplings = {(0,0):C.GC_36})

V_222 = Vertex(name = 'V_222',
               particles = [ P.W__minus__, P.W__minus__, P.W__plus__, P.W__plus__ ],
               color = [ '1' ],
               lorentz = [ L.VVVV5 ],
               couplings = {(0,0):C.GC_28})

V_223 = Vertex(name = 'V_223',
               particles = [ P.ta__plus__, P.vt, P.G__minus__ ],
               color = [ '1' ],
               lorentz = [ L.FFS4 ],
               couplings = {(0,0):C.GC_77})

V_224 = Vertex(name = 'V_224',
               particles = [ P.a, P.Z, P.G__minus__, P.G__plus__ ],
               color = [ '1' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(0,0):C.GC_52})

V_225 = Vertex(name = 'V_225',
               particles = [ P.Z, P.G0, P.H ],
               color = [ '1' ],
               lorentz = [ L.VSS1, L.VSS3 ],
               couplings = {(0,0):C.GC_45,(0,1):C.GC_51})

V_226 = Vertex(name = 'V_226',
               particles = [ P.Z, P.G__minus__, P.G__plus__ ],
               color = [ '1' ],
               lorentz = [ L.VSS1, L.VSS3 ],
               couplings = {(0,0):C.GC_50,(0,1):C.GC_49})

V_227 = Vertex(name = 'V_227',
               particles = [ P.W__minus__, P.Z, P.G0, P.G__plus__ ],
               color = [ '1' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(0,0):C.GC_8})

V_228 = Vertex(name = 'V_228',
               particles = [ P.W__minus__, P.Z, P.G__plus__, P.H ],
               color = [ '1' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(0,0):C.GC_9})

V_229 = Vertex(name = 'V_229',
               particles = [ P.W__minus__, P.Z, P.G__plus__ ],
               color = [ '1' ],
               lorentz = [ L.VVS1 ],
               couplings = {(0,0):C.GC_56})

V_230 = Vertex(name = 'V_230',
               particles = [ P.W__plus__, P.Z, P.G0, P.G__minus__ ],
               color = [ '1' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(0,0):C.GC_8})

V_231 = Vertex(name = 'V_231',
               particles = [ P.W__plus__, P.Z, P.G__minus__, P.H ],
               color = [ '1' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(0,0):C.GC_7})

V_232 = Vertex(name = 'V_232',
               particles = [ P.W__plus__, P.Z, P.G__minus__ ],
               color = [ '1' ],
               lorentz = [ L.VVS1 ],
               couplings = {(0,0):C.GC_55})

V_233 = Vertex(name = 'V_233',
               particles = [ P.a, P.W__minus__, P.W__plus__, P.Z ],
               color = [ '1' ],
               lorentz = [ L.VVVV2, L.VVVV3, L.VVVV4 ],
               couplings = {(0,0):C.GC_41,(0,1):C.GC_40,(0,2):C.GC_40})

V_234 = Vertex(name = 'V_234',
               particles = [ P.Z, P.Z, P.G0, P.G0 ],
               color = [ '1' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(0,0):C.GC_54})

V_235 = Vertex(name = 'V_235',
               particles = [ P.Z, P.Z, P.G__minus__, P.G__plus__ ],
               color = [ '1' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(0,0):C.GC_53})

V_236 = Vertex(name = 'V_236',
               particles = [ P.Z, P.Z, P.H, P.H ],
               color = [ '1' ],
               lorentz = [ L.VVSS1 ],
               couplings = {(0,0):C.GC_54})

V_237 = Vertex(name = 'V_237',
               particles = [ P.Z, P.Z, P.H ],
               color = [ '1' ],
               lorentz = [ L.VVS1 ],
               couplings = {(0,0):C.GC_70})

V_238 = Vertex(name = 'V_238',
               particles = [ P.W__minus__, P.W__plus__, P.Z, P.Z ],
               color = [ '1' ],
               lorentz = [ L.VVVV2, L.VVVV3, L.VVVV4 ],
               couplings = {(0,0):C.GC_29,(0,1):C.GC_29,(0,2):C.GC_30})

V_239 = Vertex(name = 'V_239',
               particles = [ P.e__plus__, P.ve, P.W__minus__ ],
               color = [ '1' ],
               lorentz = [ L.FFV3 ],
               couplings = {(0,0):C.GC_34})

V_240 = Vertex(name = 'V_240',
               particles = [ P.mu__plus__, P.vm, P.W__minus__ ],
               color = [ '1' ],
               lorentz = [ L.FFV3 ],
               couplings = {(0,0):C.GC_34})

V_241 = Vertex(name = 'V_241',
               particles = [ P.ta__plus__, P.vt, P.W__minus__ ],
               color = [ '1' ],
               lorentz = [ L.FFV3 ],
               couplings = {(0,0):C.GC_34})

V_242 = Vertex(name = 'V_242',
               particles = [ P.ve, P.ve, P.Z ],
               color = [ '1' ],
               lorentz = [ L.FFV2 ],
               couplings = {(0,0):C.GC_48})

V_243 = Vertex(name = 'V_243',
               particles = [ P.vm, P.vm, P.Z ],
               color = [ '1' ],
               lorentz = [ L.FFV2 ],
               couplings = {(0,0):C.GC_48})

V_244 = Vertex(name = 'V_244',
               particles = [ P.vt, P.vt, P.Z ],
               color = [ '1' ],
               lorentz = [ L.FFV2 ],
               couplings = {(0,0):C.GC_48})

V_245 = Vertex(name = 'V_245',
               particles = [ P.e__plus__, P.e__minus__, P.a ],
               color = [ '1' ],
               lorentz = [ L.FFV1 ],
               couplings = {(0,0):C.GC_3})

V_246 = Vertex(name = 'V_246',
               particles = [ P.mu__plus__, P.mu__minus__, P.a ],
               color = [ '1' ],
               lorentz = [ L.FFV1 ],
               couplings = {(0,0):C.GC_3})

V_247 = Vertex(name = 'V_247',
               particles = [ P.ta__plus__, P.ta__minus__, P.a ],
               color = [ '1' ],
               lorentz = [ L.FFV1 ],
               couplings = {(0,0):C.GC_3})

V_248 = Vertex(name = 'V_248',
               particles = [ P.ve, P.e__minus__, P.W__plus__ ],
               color = [ '1' ],
               lorentz = [ L.FFV3 ],
               couplings = {(0,0):C.GC_34})

V_249 = Vertex(name = 'V_249',
               particles = [ P.vm, P.mu__minus__, P.W__plus__ ],
               color = [ '1' ],
               lorentz = [ L.FFV3 ],
               couplings = {(0,0):C.GC_34})

V_250 = Vertex(name = 'V_250',
               particles = [ P.vt, P.ta__minus__, P.W__plus__ ],
               color = [ '1' ],
               lorentz = [ L.FFV3 ],
               couplings = {(0,0):C.GC_34})

V_251 = Vertex(name = 'V_251',
               particles = [ P.e__plus__, P.e__minus__, P.Z ],
               color = [ '1' ],
               lorentz = [ L.FFV3, L.FFV4 ],
               couplings = {(0,0):C.GC_50,(0,1):C.GC_44})

V_252 = Vertex(name = 'V_252',
               particles = [ P.mu__plus__, P.mu__minus__, P.Z ],
               color = [ '1' ],
               lorentz = [ L.FFV3, L.FFV4 ],
               couplings = {(0,0):C.GC_50,(0,1):C.GC_44})

V_253 = Vertex(name = 'V_253',
               particles = [ P.ta__plus__, P.ta__minus__, P.Z ],
               color = [ '1' ],
               lorentz = [ L.FFV3, L.FFV4 ],
               couplings = {(0,0):C.GC_50,(0,1):C.GC_44})

V_254 = Vertex(name = 'V_254',
               particles = [ P.u__tilde__, P.u, P.a ],
               color = [ 'Identity(1,2)' ],
               lorentz = [ L.FFV1 ],
               couplings = {(0,0):C.GC_2})

V_255 = Vertex(name = 'V_255',
               particles = [ P.c__tilde__, P.c, P.a ],
               color = [ 'Identity(1,2)' ],
               lorentz = [ L.FFV1 ],
               couplings = {(0,0):C.GC_2})

V_256 = Vertex(name = 'V_256',
               particles = [ P.t__tilde__, P.t, P.a ],
               color = [ 'Identity(1,2)' ],
               lorentz = [ L.FFV1 ],
               couplings = {(0,0):C.GC_2})

V_257 = Vertex(name = 'V_257',
               particles = [ P.u__tilde__, P.u, P.g ],
               color = [ 'T(3,2,1)' ],
               lorentz = [ L.FFV1 ],
               couplings = {(0,0):C.GC_12})

V_258 = Vertex(name = 'V_258',
               particles = [ P.c__tilde__, P.c, P.g ],
               color = [ 'T(3,2,1)' ],
               lorentz = [ L.FFV1 ],
               couplings = {(0,0):C.GC_12})

V_259 = Vertex(name = 'V_259',
               particles = [ P.t__tilde__, P.t, P.g ],
               color = [ 'T(3,2,1)' ],
               lorentz = [ L.FFV1 ],
               couplings = {(0,0):C.GC_12})

V_260 = Vertex(name = 'V_260',
               particles = [ P.d__tilde__, P.u, P.W__minus__ ],
               color = [ 'Identity(1,2)' ],
               lorentz = [ L.FFV3 ],
               couplings = {(0,0):C.GC_34})

V_261 = Vertex(name = 'V_261',
               particles = [ P.s__tilde__, P.c, P.W__minus__ ],
               color = [ 'Identity(1,2)' ],
               lorentz = [ L.FFV3 ],
               couplings = {(0,0):C.GC_34})

V_262 = Vertex(name = 'V_262',
               particles = [ P.b__tilde__, P.t, P.W__minus__ ],
               color = [ 'Identity(1,2)' ],
               lorentz = [ L.FFV3 ],
               couplings = {(0,0):C.GC_34})

V_263 = Vertex(name = 'V_263',
               particles = [ P.u__tilde__, P.u, P.Z ],
               color = [ 'Identity(1,2)' ],
               lorentz = [ L.FFV3, L.FFV4 ],
               couplings = {(0,0):C.GC_47,(0,1):C.GC_43})

V_264 = Vertex(name = 'V_264',
               particles = [ P.c__tilde__, P.c, P.Z ],
               color = [ 'Identity(1,2)' ],
               lorentz = [ L.FFV3, L.FFV4 ],
               couplings = {(0,0):C.GC_47,(0,1):C.GC_43})

V_265 = Vertex(name = 'V_265',
               particles = [ P.t__tilde__, P.t, P.Z ],
               color = [ 'Identity(1,2)' ],
               lorentz = [ L.FFV3, L.FFV4 ],
               couplings = {(0,0):C.GC_47,(0,1):C.GC_43})

V_266 = Vertex(name = 'V_266',
               particles = [ P.d__tilde__, P.d, P.a ],
               color = [ 'Identity(1,2)' ],
               lorentz = [ L.FFV1 ],
               couplings = {(0,0):C.GC_1})

V_267 = Vertex(name = 'V_267',
               particles = [ P.s__tilde__, P.s, P.a ],
               color = [ 'Identity(1,2)' ],
               lorentz = [ L.FFV1 ],
               couplings = {(0,0):C.GC_1})

V_268 = Vertex(name = 'V_268',
               particles = [ P.b__tilde__, P.b, P.a ],
               color = [ 'Identity(1,2)' ],
               lorentz = [ L.FFV1 ],
               couplings = {(0,0):C.GC_1})

V_269 = Vertex(name = 'V_269',
               particles = [ P.d__tilde__, P.d, P.g ],
               color = [ 'T(3,2,1)' ],
               lorentz = [ L.FFV1 ],
               couplings = {(0,0):C.GC_12})

V_270 = Vertex(name = 'V_270',
               particles = [ P.s__tilde__, P.s, P.g ],
               color = [ 'T(3,2,1)' ],
               lorentz = [ L.FFV1 ],
               couplings = {(0,0):C.GC_12})

V_271 = Vertex(name = 'V_271',
               particles = [ P.b__tilde__, P.b, P.g ],
               color = [ 'T(3,2,1)' ],
               lorentz = [ L.FFV1 ],
               couplings = {(0,0):C.GC_12})

V_272 = Vertex(name = 'V_272',
               particles = [ P.u__tilde__, P.d, P.W__plus__ ],
               color = [ 'Identity(1,2)' ],
               lorentz = [ L.FFV3 ],
               couplings = {(0,0):C.GC_34})

V_273 = Vertex(name = 'V_273',
               particles = [ P.c__tilde__, P.s, P.W__plus__ ],
               color = [ 'Identity(1,2)' ],
               lorentz = [ L.FFV3 ],
               couplings = {(0,0):C.GC_34})

V_274 = Vertex(name = 'V_274',
               particles = [ P.t__tilde__, P.b, P.W__plus__ ],
               color = [ 'Identity(1,2)' ],
               lorentz = [ L.FFV3 ],
               couplings = {(0,0):C.GC_34})

V_275 = Vertex(name = 'V_275',
               particles = [ P.d__tilde__, P.d, P.Z ],
               color = [ 'Identity(1,2)' ],
               lorentz = [ L.FFV3, L.FFV4 ],
               couplings = {(0,0):C.GC_46,(0,1):C.GC_42})

V_276 = Vertex(name = 'V_276',
               particles = [ P.s__tilde__, P.s, P.Z ],
               color = [ 'Identity(1,2)' ],
               lorentz = [ L.FFV3, L.FFV4 ],
               couplings = {(0,0):C.GC_46,(0,1):C.GC_42})

V_277 = Vertex(name = 'V_277',
               particles = [ P.b__tilde__, P.b, P.Z ],
               color = [ 'Identity(1,2)' ],
               lorentz = [ L.FFV3, L.FFV4 ],
               couplings = {(0,0):C.GC_46,(0,1):C.GC_42})

