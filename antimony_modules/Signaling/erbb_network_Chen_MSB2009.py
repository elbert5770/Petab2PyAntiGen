"""The ErbB signalling network of Chen et al. (Mol Syst Biol 2009; PEtab id Chen_MSB2009).

EGF and heregulin (HRG) bind the ErbB receptors (ErbB1 = EGFR, ErbB2, ErbB3, ErbB4), which dimerise, are phosphorylated, recruit adaptors (Shc, Grb2, Gab1, Sos), and activate the Ras/Raf/MEK/ERK
and the PI3K/PDK1/Akt branch, with phosphatases and a receptor inhibitor (``Inh``). The network was generated from rules (500 species, 827 reactions) and the SBML writes every reaction as a
reversible mass-action law, forward and backward constant in one rate (``cyt * (c1 * c2 * k1 - c3 * kd1)``), the product its only modifier. What is left to state is a table:
**107 pairs of rate constants (kf | kr) cover 827 reactions** (``REACTION_GROUPS``: ``kf | kr : reactants>product ...``; a ``^2`` is a dimerisation with stoichiometry 2, ``0`` no forward term).
Species keep PEtab's ids (``c<n>``: the SBML's display names are not unique) and live in one compartment, ``Cyt`` (volume 1), so the amounts are the concentrations the laws are written in.

The ligand is added at t = 1800 s (the cells are first left to settle): the binding constants of the ligand reactions are the ``Step*`` rules of the SBML, a constant that is 0 until a quarter-sine
ramp of 0.01 s at ``T`` and then ``A`` (``STEPS``: name -> (A, T); ``Step1`` is 1, ``StepLate`` rises at 2660 s). ``c1`` (EGF) and ``c514`` (HRG) are the conditions' concentrations. Two
parameters of the SBML, ``c515`` and ``c285`` (rules equal to 0), appear in no law and no observable and are dropped.
PEtab's three observables are sums of species over a fitted total (``AKT_t``, ``EGFR_t``, ``ERK_t``), the phosphorylated forms of Akt, ErbB1 and ERK.
"""
import re

from pyantigen.generate.module_base import PyAntiGenModule

COMP = "Cyt"

STEPS = {
    "Step10Mio": (10000000.0, 1800.0),
    "Step33": (0.0033, 1800.0),
    "Step1": (1.0, 1800.0),
    "StepMini": (1.8704e-08, 1800.0),
    "Step5": (5e-05, 1800.0),
    "StepLate": (0.0150356, 2660.0),
}

# kf factors | kr : reactants>product ...
REACTION_GROUPS = """
c1*Step10Mio | Step33 : c2>c3 c286>c499 c525>c526 c524>c529
c1*Step0 | Step0 : c288>c335
c1*k1d | Step0 : c117>c336
k2 | kd2 : c3+c499>c500 c499^2>c501 c3^2>c4 c10^2>c11 c3+c526>c527 c526^2>c528 c3+c529>c550 c499+c529>c551 c529^2>c552 c526+c529>c553 c499+c526>c554
k2b | kd2b : c3+c141>c145 c3+c140>c146 c3+c143>c147 c10+c155>c159 c10+c154>c160 c10+c156>c161 c499+c141>c492 c499+c140>c493 c499+c143>c494 c3+c502>c504 c3+c503>c505 c3+c506>c507
StepMini | Step1 : c159+c105>c123 c160+c105>c124 c161+c105>c125 c11+c105>c126 c4+c105>c116 c145+c105>c122 c146+c105>c127 c147+c105>c128 c105+c284>c129 c105+c427>c130 c105+c428>c131 c105+c429>c132 c105+c436>c133 c105+c439>c134 c105+c442>c135 c105+c483>c136 c105+c516>c137 c105+c517>c138 c105+c345>c139 c105+c355>c168 c105+c421>c169 c105+c422>c170 c500+c105>c115 c105+c527>c121 c105+c531>c2 c105+c532>c524 c105+c550>c555 c105+c551>c556 c105+c552>c557 c105+c553>c558
k4 | kd4 : c23+c12>c7 c12+c25>c88 c12+c27>c89 c12+c29>c90 c12+c34>c91 c12+c35>c92 c12+c36>c93 c12+c37>c94 c12+c252>c258 c12+c253>c259 c12+c254>c260
k4b | kd4 : c12+c189>c195 c12+c190>c196 c12+c191>c197 c12+c198>c204 c12+c199>c205 c12+c200>c206 c12+c207>c213 c12+c208>c214 c12+c209>c215 c12+c216>c222 c12+c217>c223 c12+c218>c224 c12+c225>c231 c12+c226>c232 c12+c227>c233 c12+c243>c249 c12+c244>c250 c12+c245>c251 c12+c234>c240 c12+c235>c241 c12+c236>c242 c12+c300>c301 c12+c303>c304 c12+c306>c307 c12+c309>c310 c12+c312>c313 c12+c315>c316 c12+c318>c319 c12+c321>c322 c12+c357>c358 c12+c360>c361 c12+c366>c367 c12+c369>c370 c12+c372>c373 c12+c375>c376 c12+c378>c379 c12+c381>c382 c12+c363>c364 c12+c384>c385 c12+c387>c388 c12+c390>c391 c12+c393>c394 c12+c396>c397 c12+c399>c400 c12+c402>c403
k5b | kd5b : c9+c404>c403 c9+c401>c400 c9+c398>c397 c9+c395>c394 c9+c392>c391 c9+c389>c388 c9+c386>c385 c9+c365>c364 c9+c383>c382 c9+c380>c379 c9+c377>c376 c9+c374>c373 c9+c371>c370 c9+c368>c367 c9+c362>c361 c9+c359>c358
k5 | kd5b : c9+c323>c322 c9+c320>c319 c9+c317>c316 c9+c314>c313 c9+c311>c310 c9+c308>c307 c9+c305>c304 c9+c302>c301 c9+c239>c242 c9+c238>c241 c9+c237>c240 c9+c257>c260 c9+c256>c259 c9+c255>c258 c9+c248>c251 c9+c247>c250 c9+c246>c249 c9+c230>c233 c9+c229>c232 c9+c228>c231 c9+c221>c224 c9+c220>c223 c9+c219>c222 c9+c212>c215 c9+c211>c214 c9+c210>c213 c9+c203>c206 c9+c202>c205 c9+c201>c204 c9+c194>c197 c9+c193>c196 c9+c192>c195
k5 | kd5 : c9+c68>c94 c9+c67>c93 c9+c66>c92 c9+c65>c91 c9+c21>c90 c9+c20>c89 c9+c18>c7 c9+c19>c88
k6 | Step5 : c27>c20 c2>c6 c5>c8 c15>c17 c32>c63 c33>c64 c25>c19 c29>c21 c34>c65 c35>c66 c36>c67 c37>c68 c23>c18 c348>c350 c524>c530
k6b | kd6b : c140>c154 c141>c155 c143>c156 c347>c349 c351>c353 c502>c508 c503>c512 c354>c356
k7 | kd7 : c148>c162 c149>c163 c150>c164 c289>c290 c335>c337 c336>c338 c291>c293 c294>c296 c297>c299
k8b | kd8b : c162+c14>c165 c163+c14>c166 c164+c14>c167 c149+c14>c152 c150+c14>c153
k8 | kd8 : c8+c14>c17 c5+c14>c15 c148+c14>c151 c335+c14>c341 c336+c14>c344 c337+c14>c343 c338+c14>c346 c290+c14>c293 c289+c14>c291
k10b | kd10 : c6+c16>c10 c16+c530>c10
k15 | kd15 : c9>c12
k16 | kd63 : c15+c22>c23 c17+c22>c18 c291+c22>c312 c293+c22>c314 c341+c22>c381 c346+c22>c386
k16 | kd24 : c22+c40>c39 c33+c22>c34 c64+c22>c65 c151+c22>c225 c152+c22>c226 c153+c22>c227 c165+c22>c228 c166+c22>c229 c167+c22>c230 c22+c180>c189 c22+c181>c190 c22+c182>c191 c22+c183>c192 c22+c184>c193 c22+c185>c194 c297+c22>c300 c299+c22>c302 c351+c22>c357 c353+c22>c359 c354+c22>c360 c356+c22>c362 c343+c22>c383 c344+c22>c384
k17 | kd17 : c381+c24>c387 c383+c24>c389 c384+c24>c390 c386+c24>c392 c312+c24>c315 c314+c24>c317 c18+c24>c19 c23+c24>c25 c225+c24>c234 c226+c24>c235 c227+c24>c236 c228+c24>c237 c229+c24>c238 c230+c24>c239
k18 | kd18 : c25+c26>c27 c35+c26>c36 c19+c26>c20 c66+c26>c67 c198+c26>c207 c199+c26>c208 c200+c26>c209 c201+c26>c210 c202+c26>c211 c203+c26>c212 c234+c26>c243 c235+c26>c244 c236+c26>c245 c237+c26>c246 c238+c26>c247 c239+c26>c248 c303+c26>c306 c305+c26>c308 c315+c26>c318 c317+c26>c320 c366+c26>c372 c368+c26>c374 c363+c26>c369 c365+c26>c371 c390+c26>c396 c392+c26>c398 c387+c26>c393 c389+c26>c395
k19 | kd19 : c387+c28>c393 c389+c69>c395 c390+c28>c396 c392+c69>c398 c315+c28>c318 c317+c69>c320 c303+c28>c306 c305+c69>c308 c66+c69>c67 c19+c69>c20 c35+c28>c36 c25+c28>c27 c198+c28>c207 c199+c28>c208 c200+c28>c209 c201+c69>c210 c202+c69>c211 c203+c69>c212 c234+c28>c243 c235+c28>c244 c236+c28>c245 c237+c69>c246 c238+c69>c247 c239+c69>c248 c363+c28>c369 c365+c69>c371 c366+c28>c372 c368+c69>c374
k20 | kd20 : c366+c43>c378 c368+c71>c380 c363+c43>c375 c365+c71>c377 c234+c43>c252 c235+c43>c253 c236+c43>c254 c237+c71>c255 c238+c71>c256 c239+c71>c257 c25+c43>c29 c35+c43>c37 c19+c71>c21 c66+c71>c68 c198+c43>c216 c199+c43>c217 c200+c43>c218 c201+c71>c219 c202+c71>c220 c203+c71>c221 c303+c43>c309 c305+c71>c311 c315+c43>c321 c317+c71>c323 c390+c43>c402 c392+c71>c404 c387+c43>c399 c389+c71>c401
k21 | kd21 : c315+c26>c321 c317+c26>c323 c303+c26>c309 c305+c26>c311 c66+c26>c68 c19+c26>c21 c35+c26>c37 c25+c26>c29 c198+c26>c216 c199+c26>c217 c200+c26>c218 c201+c26>c219 c202+c26>c220 c203+c26>c221 c234+c26>c252 c235+c26>c253 c236+c26>c254 c237+c26>c255 c238+c26>c256 c239+c26>c257 c363+c26>c375 c365+c26>c377 c366+c26>c378 c368+c26>c380 c387+c26>c399 c389+c26>c401 c390+c26>c402 c392+c26>c404
k22 | kd22 : c15+c31>c32 c17+c31>c63 c344+c31>c348 c346+c31>c350
k22 | kd22b : c151+c31>c171 c152+c31>c172 c153+c31>c173 c165+c31>c174 c166+c31>c175 c167+c31>c176 c291+c31>c294 c293+c31>c296 c341+c31>c347 c343+c31>c349
k23 | kd23 : c347>c351 c349>c353 c348>c354 c350>c356 c294>c297 c296>c299 c63>c64 c32>c33 c171>c180 c172>c181 c173>c182 c174>c183 c175>c184 c176>c185
k25 | kd25 : c34+c24>c35 c65+c24>c66 c189+c24>c198 c190+c24>c199 c191+c24>c200 c192+c24>c201 c193+c24>c202 c194+c24>c203 c300+c24>c303 c302+c24>c305 c360+c24>c366 c362+c24>c368 c357+c24>c363 c359+c24>c365
k28 | kd28 : c28+c41>c42 c69+c41>c70
k29 | kd29 : c71+c72>c70 c43+c45>c42
k32 | kd32 : c15+c38>c35 c17+c38>c66 c151+c38>c198 c152+c38>c199 c153+c38>c200 c165+c38>c201 c166+c38>c202 c167+c38>c203 c291+c38>c303 c293+c38>c305 c341+c38>c363 c343+c38>c365 c344+c38>c366 c346+c38>c368
k33 | kd33 : c40+c30>c38
k34 | kd34 : c15+c30>c25 c17+c30>c19 c151+c30>c234 c152+c30>c235 c153+c30>c236 c165+c30>c237 c166+c30>c238 c167+c30>c239 c291+c30>c315 c293+c30>c317 c341+c30>c387 c343+c30>c389 c344+c30>c390 c346+c30>c392
k35 | kd35 : c22+c24>c30
k36 | kd36 : c40>c31
k37 | kd37 : c15+c40>c33 c15+c39>c34 c17+c40>c64 c17+c39>c65 c151+c40>c180 c152+c40>c181 c153+c40>c182 c165+c40>c183 c166+c40>c184 c167+c40>c185 c151+c39>c189 c152+c39>c190 c153+c39>c191 c165+c39>c192 c166+c39>c193 c167+c39>c194 c291+c40>c297 c293+c40>c299 c291+c39>c300 c293+c39>c302 c341+c40>c351 c343+c40>c353 c344+c40>c354 c346+c40>c356 c341+c39>c357 c343+c39>c359 c344+c39>c360 c346+c39>c362
k40 | kd40 : c39+c24>c38
k41 | kd41 : c33+c30>c35 c64+c30>c66 c180+c30>c198 c181+c30>c199 c182+c30>c200 c183+c30>c201 c184+c30>c202 c185+c30>c203 c297+c30>c303 c299+c30>c305 c351+c30>c363 c353+c30>c365 c354+c30>c366 c356+c30>c368
k42 | kd42 : c72+c44>c73 c45+c44>c46
k43 | kd43 : c41+c44>c46 c41+c44>c73
k44 | kd52 : c72+c75>c76 c72+c47>c74 c45+c47>c48 c45+c49>c50
k45 | kd45 : c45+c49>c48 c72+c75>c74
k47 | kd47 : c45+c51>c50 c72+c77>c76
k48 | kd48 : c77+c53>c78 c51+c53>c52
k49 | kd49 : c49+c53>c52 c47+c53>c54 c47+c53>c79 c75+c53>c78
k50 | kd50 : c75+c53>c79 c49+c53>c54
k52 | kd44 : c51+c55>c56 c51+c57>c58 c77+c55>c80 c77+c81>c82
k53 | kd53 : c77+c81>c80 c51+c57>c56
k55 | kd55 : c51+c59>c58 c77+c83>c82
k56 | kd56 : c59+c60>c61 c83+c60>c84
k57 | kd57 : c81+c60>c84 c57+c60>c61 c55+c60>c62 c55+c60>c85
k58 | kd58 : c57+c60>c62 c81+c60>c85
k60 | kd60 : c6>c86 c11>c86 c17>c86 c18>c86 c19>c86 c20>c86 c21>c86 c63>c86 c64>c86 c65>c86 c66>c86 c67>c86 c68>c86
k60b | kd60b : c154>c86 c155>c86 c156>c86
k60b | kd60 : c192>c86 c193>c86 c194>c86 c201>c86 c202>c86 c203>c86 c210>c86 c211>c86 c212>c86 c219>c86 c220>c86 c221>c86 c228>c86 c229>c86 c230>c86 c246>c86 c247>c86 c248>c86 c255>c86 c256>c86 c257>c86 c237>c86 c238>c86 c239>c86 c425>c86 c293>c86 c296>c86 c299>c86 c302>c86 c308>c86 c311>c86 c314>c86 c317>c86 c320>c86 c323>c86
k60c | kd60 : c349>c86 c350>c86 c353>c86 c356>c86 c359>c86 c368>c86 c362>c86 c365>c86 c377>c86 c380>c86 c386>c86 c383>c86 c389>c86 c392>c86 c371>c86 c374>c86 c395>c86 c398>c86 c401>c86 c404>c86
k61 | kd61 : c16>c13
k62b | kd60b : c159>c86 c160>c86 c161>c86 c518>c86 c519>c86 c421>c86 c422>c86 c339>c86 c340>c86
k64 | kd64 : c25+c59>c95 c19+c83>c96 c35+c59>c97 c66+c83>c98 c24+c59>c101 c24+c83>c102
k65 | kd65 : c59+c99>c95 c59+c419>c97 c59+c103>c101 c83+c100>c96 c83+c420>c98 c83+c103>c102
k66 | kd66 : c287+c486>c104 c287+c447>c263 c287+c445>c261 c287+c460>c408
k67 | kd67 : c287+c446>c262 c287+c454>c324 c287+c457>c405
k68 | kd68b : c405+c106>c453 c106+c453>c467 c106+c467>c468 c106+c468>c469 c106+c469>c470 c106+c470>c471
k68 | kd68 : c324+c106>c452 c104+c106>c448 c261+c106>c449 c262+c106>c450 c263+c106>c451
k69 | kd69 : c106+c107>c108 c106+c112>c495
k70 | kd70 : c495+c109>c496 c108+c109>c110
k71 | kd71 : c112+c111>c110
k72 | kd72 : c111+c497>c496
k74 | kd74 : c497+c113>c498
k73 | kd73 : c112+c113>c114
k75 | kd75 : c107+c113>c114 c112+c113>c498
k76 | kd76 : c106+c109>c111
k94b | kd94 : c163+c280>c281 c164+c280>c282
k94 | kd94 : c8+c280>c415 c290+c280>c283 c337+c280>c417 c338+c280>c418 c162+c280>c416
k95 | kd95 : c159+c280>c416 c160+c280>c281 c161+c280>c282 c11+c280>c415 c425+c280>c283 c339+c280>c417 c340+c280>c418
k96 | kd96 : c87^2>c289
k101 | kd101 : c23+c103>c99 c18+c103>c100 c34+c103>c419 c65+c103>c420
k102 | kd102 : c330^2>c5 c87+c330>c148 c330+c331>c149 c330+c332>c150
k103 | kd103 : c141+c87>c284 c141+c140>c288 c141+c143>c117 c87+c331>c335 c87+c332>c336 c502+c87>c509 c140+c502>c510 c143+c502>c511 c141+c503>c513
k104 | kd104 : c461+c444>c462 c444+c279>c482
k105 | kd105 : c23+c426>c483 c225+c426>c427 c226+c426>c428 c227+c426>c429 c312+c426>c436 c381+c426>c439 c384+c426>c442
k106b | kd106b : c104+c444>c448 c261+c444>c449 c262+c444>c450 c263+c444>c451
k106 | kd106 : c324+c444>c452 c405+c444>c453 c408+c444>c455 c453+c444>c467 c467+c444>c468 c468+c444>c469 c469+c444>c470 c470+c444>c471
k107 | kd107 : c445+c463>c464 c446+c463>c465 c447+c463>c466 c454+c463>c473 c457+c463>c476 c460+c463>c479 c486+c463>c489
k108 | kd108 : c427+c463>c464 c428+c463>c465 c429+c463>c466 c436+c463>c473 c439+c463>c476 c442+c463>c479 c483+c463>c489
k109 | kd109 : c106+c279>c482 c106+c461>c462
k110 | kd110 : c59+c486>c431 c83+c486>c432 c59+c445>c433 c83+c445>c434 c59+c446>c435 c83+c446>c437 c59+c447>c438 c83+c447>c440 c59+c454>c474 c83+c454>c475 c59+c457>c477 c83+c457>c478 c59+c460>c480 c83+c460>c481
k111 | kd111 : c59+c491>c477 c83+c491>c478 c59+c490>c474 c83+c490>c475 c59+c410>c438 c83+c410>c440 c59+c409>c435 c83+c409>c437 c59+c430>c433 c83+c430>c434 c59+c488>c431 c83+c488>c432 c59+c487>c480 c83+c487>c481
k112 | kd112 : c26+c104>c264 c26+c261>c265 c26+c262>c266 c26+c263>c267 c26+c324>c268 c26+c405>c269 c26+c408>c325
k113 | kd113 : c28+c104>c264 c28+c261>c265 c28+c262>c266 c28+c263>c267 c28+c324>c268 c28+c405>c269 c28+c479>c325
k114 | kd114 : c45+c497>c472 c72+c497>c484
k115 | kd115 : c497+c485>c472 c497+c485>c484
StepLate | kd116 : c60>c520
k117 | kd117 : c488+c521>c522 c490+c521>c523 c409+c521>c411 c410+c521>c412 c491+c521>c456 c430+c521>c424 c487+c521>c407
k118 | kd118 : c486+c521>c522 c454+c521>c523 c446+c521>c411 c447+c521>c412 c457+c521>c456 c445+c521>c424 c460+c521>c407
c514*Step10Mio | kd119 : c140>c142 c143>c144
k120 | kd120 : c141+c142>c355 c155+c157>c421 c141+c144>c345 c155+c158>c422
k120b | kd120 : c2+c142>c516 c2+c144>c517 c6+c157>c518 c6+c158>c519
k123h | kd123h : c105+c5>c115 c105+c5>c121 c105+c5>c556 c105+c5>c558
k123 | kd123 : c105+c5>c116 c105+c148>c122 c105+c162>c123 c105+c163>c124 c105+c164>c125 c105+c8>c126 c105+c149>c127 c105+c150>c128 c105+c289>c129 c105+c445>c130 c105+c446>c131 c105+c447>c132 c105+c454>c133 c105+c457>c134 c105+c460>c135 c105+c486>c136 c105+c149>c137 c105+c150>c138 c336+c105>c139 c335+c105>c168 c105+c337>c169 c105+c338>c170 c105+c5>c555 c105+c5>c557
0 | kd10 : c154>c157
0 | kd97 : c531>c286
0 | kd98 : c141>c502
0 | kd99 : c143>c503
0 | kd100 : c140>c506
0 | kd97c : c532>c525
"""

OBSERVABLES = {
    "AKT_PP": "(c472 + c484 + c497 + c498) / AKT_t",
    "ERB_B1_P_tot": "(2 * c5 + 2 * c7 + 2 * c8 + 2 * c15 + 2 * c17 + 2 * c18 + 2 * c19 + 2 * c20 + 2 * c21 + 2 * c23 + 2 * c25 + 2 * c27 + 2 * c29 + 2 * c32 + 2 * c33 + 2 * c34 + 2 * c35 + 2 * c36 + 2 * c37 + 2 * c63 + 2 * c64 + 2 * c65 + 2 * c66 + 2 * c67 + 2 * c68 + 2 * c88 + 2 * c89 + 2 * c90 + 2 * c91 + 2 * c92 + 2 * c93 + 2 * c94 + 2 * c95 + 2 * c96 + 2 * c97 + 2 * c98 + 2 * c99 + 2 * c100 + 2 * c104 + c130 + c131 + c132 + 2 * c136 + c148 + c149 + c150 + c151 + c152 + c153 + c162 + c163 + c164 + c165 + c166 + c167 + c171 + c172 + c173 + c174 + c175 + c176 + c180 + c181 + c182 + c183 + c184 + c185 + c189 + c190 + c191 + c192 + c193 + c194 + c195 + c196 + c197 + c198 + c199 + c200 + c201 + c202 + c203 + c204 + c205 + c206 + c207 + c208 + c209 + c210 + c211 + c212 + c213 + c214 + c215 + c216 + c217 + c218 + c219 + c220 + c221 + c222 + c223 + c224 + c225 + c226 + c227 + c228 + c229 + c230 + c231 + c232 + c233 + c234 + c235 + c236 + c237 + c238 + c239 + c240 + c241 + c242 + c243 + c244 + c245 + c246 + c247 + c248 + c249 + c250 + c251 + c252 + c253 + c254 + c255 + c256 + c257 + c258 + c259 + c260 + c261 + c262 + c263 + 2 * c264 + c265 + c266 + c267 + c281 + c282 + c409 + c410 + c411 + c412 + 2 * c415 + c416 + 2 * c419 + 2 * c420 + c427 + c428 + c429 + 2 * c431 + 2 * c432 + c433 + c434 + c435 + c437 + c438 + c440 + c445 + c446 + c447 + 2 * c448 + c449 + c450 + c451 + c464 + c465 + c466 + 2 * c483 + 2 * c486 + 2 * c489) / EGFR_t",
    "ERK_PP": "(c59 + c61 + c83 + c84 + c95 + c96 + c97 + c98 + c101 + c102 + c431 + c432 + c433 + c434 + c435 + c437 + c438 + c440 + c474 + c475 + c477 + c478 + c480 + c481) / ERK_t",
}


def reaction_groups():
    """[(forward factors, backward constant, [(reactants, product), ...]), ...] from the table above."""
    out = []
    for line in REACTION_GROUPS.strip().splitlines():
        head, rest = line.split(" : ")
        kf, kr = (x.strip() for x in head.split("|"))
        rows = [tuple(item.split(">")) for item in rest.split()]
        out.append((None if kf == "0" else kf, kr, rows))
    return out


def smooth_step(amplitude, t_on):
    """PEtab's rule: 0 before ``t_on - 0.01``, a quarter sine up to ``amplitude`` over 0.01 s, ``amplitude`` from ``t_on`` on."""
    a, t1, t0 = repr(amplitude), repr(t_on), repr(round(t_on - 0.01, 6))
    return (f"{a} * piecewise(0, (time - {t1}) < 0, 1) + sin(50 * pi * (time - {t0})) * "
            f"({a} * piecewise(0, (time - {t0}) < 0, 1) - {a} * piecewise(0, (time - {t1}) < 0, 1))")


def species_of(text):
    """The species ids a rate or observable text mentions (``c<n>``), without the parameters ``c1``, ``c514`` of the conditions."""
    return sorted(set(re.findall(r"\bc\d+\b", text)) - {"c1", "c514"})


def _S(token):
    """``c141`` -> ``c141_Cyt`` (``c141^2`` keeps its exponent)."""
    return re.sub(r"\b(c\d+)\b", rf"\1_{COMP}", token)


class ErbBNetwork_Chen_MSB2009(PyAntiGenModule):
    """The 827 reactions and the smoothed steps."""

    def build(self):
        n = 0
        for kf, kr, rows in reaction_groups():
            for reactants, product in rows:
                n += 1
                left = reactants.split("+")
                forward = "" if kf is None else f"{kf} * " + " * ".join(_S(x) for x in left)
                rate = f"{forward} - {kr} * {_S(product)}" if forward else f"-{kr} * {_S(product)}"
                self.add_reaction(f"r{n}", [_S(re.sub(r"\^2$", "", x)) for x in left for _ in range(2 if x.endswith("^2") else 1)], [_S(product)], "custom", f"V_{COMP} * ({rate})")
        for name, (amplitude, t_on) in STEPS.items():
            self.add_rule(f"{name} := {smooth_step(amplitude, t_on)}")


class Observables_Chen_MSB2009(PyAntiGenModule):
    """PEtab's three observables: a sum of species over a fitted total."""

    def build(self):
        for name, formula in OBSERVABLES.items():
            self.add_rule(f"{name} := {_S(formula)}")
