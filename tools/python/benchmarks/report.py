"""Validation report as a PDF (Dutch): python -m benchmarks.report bench.json out.pdf [--gsa gsa.json] [--bridge bridge.json]

bench.json comes from `python -m benchmarks.run --json bench.json`. The optional files hold comparisons with
project data that is not in this repository.
"""
from __future__ import annotations

import argparse
import datetime
import json
from collections import OrderedDict

from reportlab.graphics.charts.lineplots import LinePlot
from reportlab.graphics.shapes import Drawing, Line, String
from reportlab.graphics.widgets.markers import makeMarker
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import KeepTogether, PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

FONT, BOLD = "Helvetica", "Helvetica-Bold"
for name, path in (("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"), ("DejaVu-Bold", "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf")):
    try:
        pdfmetrics.registerFont(TTFont(name, path))
        FONT, BOLD = "DejaVu", "DejaVu-Bold"
    except Exception:
        pass
pdfmetrics.registerFontFamily(FONT, normal=FONT, bold=BOLD, italic=FONT, boldItalic=BOLD)

INK = colors.HexColor("#1b2a3a")
ACC = colors.HexColor("#1f5f8b")
GRID = colors.HexColor("#c9d1d9")
HEAD = colors.HexColor("#eef2f5")
BAD = colors.HexColor("#b42318")

body = ParagraphStyle("body", fontName=FONT, fontSize=9, leading=12.5, textColor=INK, spaceAfter=5)
small = ParagraphStyle("small", parent=body, fontSize=7.5, leading=9.5, spaceAfter=0)
smallb = ParagraphStyle("smallb", parent=small, fontName=BOLD)
h1 = ParagraphStyle("h1", fontName=BOLD, fontSize=14, leading=18, textColor=ACC, spaceBefore=10, spaceAfter=6)
h2 = ParagraphStyle("h2", fontName=BOLD, fontSize=10.5, leading=14, textColor=INK, spaceBefore=8, spaceAfter=3)
title = ParagraphStyle("title", fontName=BOLD, fontSize=22, leading=26, textColor=ACC, spaceAfter=4)
sub = ParagraphStyle("sub", parent=body, fontSize=11, leading=15, textColor=INK)
bullet = ParagraphStyle("bullet", parent=body, leftIndent=10, bulletIndent=0, spaceAfter=2)

# per benchmark function: (chapter, heading, description)
TEXT = OrderedDict([
    ("patch_test", ("solids", "Patchtest", "Een vervormd blok onder gelijkmatige trek. Elk elementtype moet de gelijkmatige spanning exact weergeven; dat is de basisvoorwaarde voor convergentie.")),
    ("thermal_block", ("solids", "Temperatuurbelasting", "Een blok dat vrij mag uitzetten (geen spanning) en een blok dat volledig verhinderd is (spanning E·α·ΔT / (1 − 2ν))." )),
    ("hanging_bar", ("solids", "Hangende staaf onder eigen gewicht", "Verlenging en spanning aan de inklemming tegen de exacte oplossing.")),
    ("lame_cylinder", ("solids", "Dikwandige cilinder (Lamé)", "Inwendige druk, vlakke vervormingstoestand. Radiale verplaatsing en spanningen tegen de oplossing van Lamé.")),
    ("nafems_le10", ("solids", "NAFEMS LE10: dikke elliptische plaat", "De standaardtest voor volume-elementen: σ<sub>yy</sub> in punt D moet −5,38 MPa zijn. Grove en fijne netten zoals NAFEMS voorschrijft.")),
    ("cantilever_gap", ("contact", "Uitkraging die op een aanslag komt", "Een veer met speling (gap) onder het uiteinde. Na sluiten van de speling volgt de exacte verdeling tussen ligger en aanslag.")),
    ("beam_liftoff", ("contact", "Doorgaande ligger die van een oplegging licht", "Oplegging die alleen druk opneemt. De ligger komt los en draagt dan over de andere steunpunten.")),
    ("footing_liftoff", ("contact", "Strook op verende bedding met opwippen", "Bedding die alleen druk opneemt onder een excentrisch belaste stijve strook: contactlengte en randdruk tegen de evenwichtsoplossing.")),
    ("stacked_blocks", ("contact", "Twee blokken op elkaar", "Contactvlak van knoop-op-knoop drukveren tussen volume-elementen: gelijkmatige drukoverdracht.")),
    ("hertz", ("contact", "NAFEMS contactbenchmark 1: cilinder op blok (Hertz)", "Stalen cilinder R = 50 mm op een aluminium blok, 35 kN/mm. Halve contactbreedte 6,21 mm en maximale contactdruk 3585 MPa volgens Hertz.")),
    ("friction_block", ("contact", "Blok op een vlak met wrijving", "Een knoop wordt met 1 kN op een vlak gedrukt en opzij geduwd tegen een slappe veer. Onder μN blijft hij kleven en draagt de wrijving bijna alles; daarboven glijdt hij en is de wrijving precies μN.")),
    ("friction_bar", ("contact", "Staaf op een vlak: gedeeltelijk glijden en ontlasten", "Een staaf wordt over zijn lengte op een vlak gedrukt en aan het eind getrokken. De staaf glijdt over de lengte F/(μp); de rest kleeft. Bij het loslaten glijdt de helft van die lengte terug en blijft er een verplaatsing over. De drie toestanden zijn drie gevallen van één taak die als lastgeschiedenis worden doorgerekend (uitbreiding <i>sequence</i>).")),
    ("hertz_surface", ("surface", "NAFEMS contactbenchmark 1 met niet passende netten", "Dezelfde cilinder op het blok als in het hoofdstuk Contact, nu met vlakcontact: 32 elementen op de cilinder tegen 21 op het blok over dezelfde breedte. De knopen van de cilinder zoeken zelf het vlak van het blok onder zich. De contactbreedte en de top van de drukverdeling (een ellips door de knoopdrukken) kloppen binnen 1 %; de druk per knoop wijkt tot 12 % af van die ellips. Dat hoort bij knoop-op-vlak contact met niet passende netten.")),
    ("solid_on_solid", ("surface", "Volume op volume met wrijving", "Een blok van 4 × 4 elementen op een voet van 5 × 5 elementen, aangedrukt met 0,2 MPa en opzij geduwd, met slappe veren die het blok tegenhouden. Bij een duw van de helft van μN kleeft het blok en draagt de wrijving de duw; bij anderhalf keer μN glijdt het en is de wrijving precies μN.")),
    ("shell_on_solid", ("surface", "Schaal op volume met wrijving", "Dezelfde proef met een schaal van 20 mm als bovenste lichaam. Het contactvlak van de schaal ligt een halve dikte onder de knopen; de rotaties van de schaalknopen tellen mee in de verschuiving van dat vlak.")),
    ("solid_on_shell", ("surface", "Volume op schaal met wrijving", "Het blok van volume-elementen op een schaal als ondergrond (de schaal is vastgehouden).")),
    ("shell_on_shell", ("surface", "Schaal op schaal met wrijving", "Twee schalen op elkaar; de middenvlakken liggen een dikte uit elkaar, de vlakken raken elkaar.")),
    ("leaf_springs", ("surface", "Twee uitkragende platen met een spleet", "Twee uitkragende platen boven elkaar met 4 mm ruimte ertussen, als schalen met 10 en 7 elementen over de lengte. De bovenste krijgt een last op zijn eind, buigt door tot hij de onderste raakt, en daarna dragen ze samen. Het contact zit alleen op de eindlijn. Zonder wrijving, om met de liggertheorie te kunnen vergelijken.")),
    ("leaf_springs_members", ("surface", "Contact gedefinieerd in het constructiemodel", "Dezelfde twee platen, nu als twee Shells in het constructiemodel met een Contact ertussen. De rekenelementen verwijzen met <i>source</i> naar hun Shell; de rekenkern zoekt daarmee zelf de elementen van beide vlakken. De uitkomsten zijn gelijk aan die van het vorige model.")),
    ("contact_region", ("surface", "Contact op een deel van een vlak", "Een plaat (Shell) ligt op een blok (Solid). Het Contact in het constructiemodel is beperkt tot een strook van de plaat, gegeven als <i>region</i> (een gesloten keten van knopen), en tot het bovenvlak van het blok, gegeven als nummer in <i>faces</i>. Zo wordt een vlak uit het geometriemodel vastgelegd: het geometriemodel kent zelf geen vlakken, dus het vlak staat er als omtrek. Gecontroleerd wordt dat precies de knopen binnen de strook meedoen en dat de som van de contactkrachten de belasting is. Dit is een controle van de selectie en van het evenwicht, geen vergelijking met een gepubliceerde waarde.")),
    ("sliding_block", ("surface", "Grote verschuiving: blok over een strook geschoven", "Een blok van 100 mm met 500 N erop ligt op een vrij opgelegde strook van 2 m (40 elementen) en wordt 0,45 m verschoven, negen elementlengtes. Met <i>sliding: finite</i> wordt de koppeling in elke iteratie opnieuw gemaakt op de vervormde geometrie, zodat de contactdruk met het blok meegaat. Getoetst: de resultante van de contactdruk ligt onder het midden van het verschoven blok, en de doorbuiging van de strook volgt de liggertheorie voor de last op de nieuwe plaats. Met kleine verschuivingen zou de last op de oude plaats blijven staan.")),
    ("sliding_block_friction", ("surface", "Grote verschuiving met wrijving", "Hetzelfde blok met wrijving 0,2, nu als lastgeschiedenis in 18 stappen. Het blok wordt bovenaan geduwd en de wrijving werkt onderaan, dus de resultante van de contactdruk schuift mu maal de hoogte naar voren: 10 mm. De wrijving is mu maal de normaalkracht. De rekenkern heeft hier veel iteraties nodig (stappen worden verkleind); de uitkomst klopt.")),
    ("self_contact", ("surface", "Zelfcontact: gevouwen strook", "Twee benen van één gevouwen strook (met een lijf aan de wortel) met 4 mm ertussen. Het contact noemt hetzelfde vlak als slave en als master: elke knoop wordt getoetst tegen alle elementvlakken van het vlak, behalve zijn eigen vlakken en de buren daarvan. Uitkomst volgens de liggertheorie, gelijk aan de twee losse platen.")),
    ("beam_on_plate", ("surface", "Staaf op plaat", "Een uitkragende staaf (balkelementen) boven een uitkragende plaat. De staaf is een lijn in het contactvlak: de as, met <i>offset</i> de afstand van de as tot de contactlijn (de halve hoogte) en <i>width</i> de breedte van de contactstrook. Uitkomst volgens de liggertheorie.")),
    ("beam_on_plate_members", ("surface", "Staaf op plaat in het constructiemodel", "Hetzelfde, met het Contact tussen de Beam en de Shell van het constructiemodel.")),
    ("crossing_beams", ("surface", "Twee kruisende staven", "Twee vrij opgelegde staven kruisen elkaar in het midden met 2 mm ruimte. Waar twee lijnen kruisen komt één contactpunt tussen de dichtstbijzijnde punten van de assen, met de offsets van beide. De contactkracht en de doorbuigingen volgen de liggertheorie.")),
    ("edge_on_plate", ("surface", "Plaatrand op plaat", "Een strook op zijn kant (schalen, buiging in het eigen vlak) boven een uitkragende plaat. De onderrand van de strook is de contactlijn, opgegeven als rij knopen; de breedte is de plaatdikte. Vergeleken met de liggertheorie met afschuifvervorming van de hoge strook.")),
    ("edge_on_plate_members", ("surface", "Plaatrand op plaat in het constructiemodel", "Hetzelfde, met het Contact op rand 1 van de Shell in het constructiemodel (<i>edges</i>); de rekenkern zoekt zelf de knopen op die rand.")),
    ("simply_supported_plate", ("shells", "Vrij opgelegde vierkante plaat", "Gelijkmatige last. Doorbuiging 0,00406 q·a⁴/D en moment 0,0479 q·a² volgens Timoshenko.")),
    ("membrane_cantilever", ("shells", "Uitkraging als schijf", "Schaalelementen in hun vlak belast, tegen de liggertheorie met afschuiving.")),
    ("scordelis_lo", ("shells", "Scordelis-Lo dak", "Cilinderschaal onder eigen gewicht; verticale verplaatsing midden vrije rand 0,3024 (MacNeal & Harder).")),
    ("plate_buckling", ("shells", "Plooi van een vrij opgelegde plaat", "Kritieke drukspanning met plooifactor k = 4.")),
    ("nafems_le1", ("shells", "NAFEMS LE1: elliptische schijf", "Schaalelementen in hun vlak; trek van 10 MPa loodrecht op de buitenste ellips. σ<sub>yy</sub> in punt D aan de binnenrand moet 92,7 MPa zijn (The Standard NAFEMS Benchmarks, 1990). Het net is naar de binnenrand verfijnd; de spanning is het gemiddelde van de elementen in het knooppunt. Een geconvergeerde oplossing van ESRD (StressCheck) geeft 92,70 MPa.")),
    ("nafems_le2", ("shells", "NAFEMS LE2: cilinderschaal met randmoment", "Sector van 30° van een cilinder (R = 1 m, t = 10 mm, 0,5 m lang), aan één rechte rand ingeklemd en aan de andere belast met 1 kNm/m. De ringspanning aan het oppervlak is overal 6·M/t² = 60 MPa: een patchtest voor gekromde schalen. Ook op het vervormde net van NAFEMS (de binnenknoop op 20° en 0,3 m) komt de rekenkern daar exact op uit. Het randmoment is als knoopmomenten gegeven, verdeeld naar de werkelijke lengte van de randen.")),
    ("nafems_le3", ("shells", "NAFEMS LE3: halve bol met puntlasten (MITC4, MITC9)", "Halve bol, R = 10 m, t = 40 mm, met twee radiale puntlasten van 2 kN op de evenaar (kwart model): u<sub>x</sub> in A = 185 mm. Het net van een achtste bol bestaat uit drie gebieden met getordeerde vierhoeken. Het vlakke quad4-element projecteert elk element op een vlak en is hier veel te stijf (68, 126, 165 en 176 mm bij 8, 16, 32 en 48 elementen per gebied); daarom staat deze test alleen met de gekromde elementen in de controles: MITC4 −0,9 % bij 768 en −0,3 % bij 3072 elementen, MITC9 −0,9 % bij 48 en −0,3 % bij 192 elementen.")),
    ("nafems_le5", ("shells", "NAFEMS LE5: Z-profiel op wringing", "Uitkraging van 10 m, lijf 2 m, flenzen 1 m, t = 0,1 m; wringend moment 1,2 MNm als twee schuifkrachten van 0,6 MN op de eindranden van de flenzen. De normaalspanning door verhinderde welving op de vrije rand van een flens bij x = 2,5 m moet −108 MPa zijn. Het schaalmodel geeft −110,6 tot −111,1 MPa (+2,4 à 2,9 %); een geconvergeerd volumemodel van ESRD geeft −109,5 MPa (+1,4 %). De NAFEMS-waarde ligt dus zelf aan de lage kant; de tolerantie is 3 %.")),
    ("nafems_le6", ("shells", "NAFEMS LE6: scheve plaat", "Ruitvormige plaat van 1 m met een hoek van 30°, t = 10 mm, vrij opgelegd (alleen u<sub>z</sub> vast), 0,7 kPa. Grootste hoofdspanning aan de onderzijde in het midden: 0,802 MPa volgens NAFEMS (plaattheorie). De stompe hoeken zijn singulier, zodat de waarde langzaam convergeert: quad4 32×32 geeft −0,8 %, 64×64 +0,8 %, en een geconvergeerd 3D-model van ESRD geeft 0,820 MPa (+2,2 %). Daarom een tolerantie van 3 %.")),
    ("solid_shell_patch_test", ("shells", "Solid-shell: patchtest", "Een wand van 2 × 2 solid-shell-elementen, in zijn vlak vervormd, onder gelijkmatige trek: de spanning moet overal exact gelijk zijn. Een vervorming door de dikte heen hoort niet bij een wand en valt buiten deze test: daar geven de aangenomen rekken van dwarskracht en dikte een constante rek niet exact weer (ongeveer 4 %).")),
    ("solid_shell_plate", ("shells", "Solid-shell: vrij opgelegde dunne plaat", "Eén laag hex8-elementen met de solid-shell-formulering (aangenomen rekken voor dwarskracht en dikte, versterkte rekken tegen membraan- en Poisson-blokkering), a/t = 100: doorbuiging en spanning aan de onderkant tegen Timoshenko. Ter vergelijking: het gewone hex8 met incompatibele modi is op het net van 8 × 8 26 % te stijf; dat staat niet in de controles.")),
    ("solid_shell_scordelis_lo", ("shells", "Solid-shell: Scordelis-Lo dak", "Het cilinderdak met één laag solid-shell-elementen: 0,3024 (MacNeal & Harder).")),
    ("solid_shell_hemisphere", ("shells", "Solid-shell: halve bol met puntlasten", "De halve bol met het gat van 18° (R/t = 250) met één laag solid-shell-elementen: 0,0924. Het volume-element rekent de dikte driedimensionaal en komt iets boven de schaalwaarde uit (+1 %). Het gewone hex8 is op 16 × 16 24 % te stijf.")),
    ("solid_shell_twisted_beam", ("shells", "Solid-shell: getordeerde ligger", "De getordeerde ligger met één laag solid-shell-elementen, die elk getordeerd zijn: binnen 1 % bij 4 × 24 elementen.")),
    ("elastica", ("nonlinear", "Uitkraging met dwarskracht aan het eind (elastica)", "Grote verplaatsingen, P·L²/EI = 10. Hetzelfde probleem met staven, schalen en volume-elementen, tegen de exacte oplossing met elliptische integralen.")),
    ("rollup", ("nonlinear", "Uitkraging oprollen tot een cirkel", "Eindmoment M = 2π·EI/L. Bij de helft van het moment een halve cirkel, bij het volle moment komt het uiteinde terug bij de inklemming.")),
    ("truss_snap", ("nonlinear", "Doorslag van een tweestaafsvakwerk", "Booglengtemethode voorbij het limietpunt, tegen de gesloten oplossing.")),
    ("hinged_roof", ("nonlinear", "Scharnierend cilinderdak met puntlast", "Doorslag van een schaal (Sze, Liu & Lo 2004). Bovenste en onderste limietlast uit het gevolgde pad.")),
    ("hinged_roof_mitc4", ("nonlinear", "Scharnierend cilinderdak met MITC4", "Hetzelfde doorslagprobleem met het gekromde MITC4-element: de corotatie werkt met zijn lineaire stijfheid op dezelfde manier als bij het vlakke element.")),
    ("hinged_roof_mitc9", ("nonlinear", "Scharnierend cilinderdak met MITC9", "Hetzelfde doorslagprobleem met het gekromde MITC9-element op 4 × 4 elementen (evenveel knopen als 8 × 8 MITC4): bovenste limietlast +1,4 %, onderste +0,6 %.")),
    ("plastic_bar", ("plastic", "Staaf voorbij de vloeigrens", "Eén volume-element, Von Mises met lineaire versteviging: exact.")),
    ("plastic_cylinder", ("plastic", "Dikwandige cilinder, ideaal plastisch", "Bezwijkdruk 2·f<sub>y</sub>/√3 · ln(b/a) = 192,09 MPa (Hill; de Souza Neto e.a.).")),
    ("plastic_beam", ("plastic", "Staaf van volume-elementen in plastische buiging", "Opgelegde kromming tot 5 maal de vloeikromming. Moment tegen M/M<sub>y</sub> = 1,5·(1 − (κ<sub>y</sub>/κ)²/3) voor een rechthoekige doorsnede.")),
    ("nafems_nl7", ("plastic", "NAFEMS NL7A/B: plastisch bezwijken van een vierkante plaat", "Vierkante plaat (L = 40, t = 0,4, Von Mises, f<sub>y</sub> = 30, ideaal plastisch) onder gelijkmatige druk, vrij opgelegd (A) of ingeklemd (B). De referentie zijn de onder- en bovengrenzen van Ramsay (2019): p·L²/m<sub>p</sub> tussen 25,01 en 25,02 (A) en tussen 43,97 en 45,29 (B). Ramsay toont aan dat de NAFEMS-doelwaarde van NL7B 13 % te hoog is: een voorbeeld dat ook een gepubliceerde benchmark gecontroleerd moet worden. Kwart model, kleine verplaatsingen, verplaatsingssturing in het midden; de bezwijklast is de hoogste last op het pad. Voor A is de tolerantie 0,5 %, voor B de halve breedte tussen de grenzen (1,5 %).")),
    ("plastic_frames", ("plastic", "Staven met plasticiteit in vezels", "De doorsnede is in vezels verdeeld, elk met een elastisch-plastische wet; per element vijf doorsneden (Gauss-Lobatto), zodat de einden, waar scharnieren ontstaan, doorsneden zijn. Gecontroleerd: het moment van een rechthoek bij opgelegde kromming, en de bezwijklasten van de plastische scharniertheorie voor een ingeklemde ligger, een eenzijdig ingeklemde ligger en een portaal met een I-profiel. De bezwijklast wordt van boven benaderd: met grove elementen is hij te hoog (8 % bij elementen van L/8, 1,5 % bij L/32), dus bij een scharnier is een fijn net nodig. Vezels zijn er voor de parametrische doorsneden rechthoek, I-profiel en koker; staven met een andere doorsnede, met scharnieren of met verloop blijven elastisch.")),
    ("plastic_shell", ("plastic", "Schalen met plasticiteit in lagen", "Een strook in trek met versteviging (exact) en een strook in zuivere buiging, ideaal plastisch, met opgelegde hoekverdraaiing. De doorsnede is door de dikte in 9 lagen verdeeld (regel van Simpson), elke laag in vlakspanning; de dwarskracht blijft elastisch. Het element tri3 is in plastische buiging tot 8 % te stijf en dus aan de onveilige kant: de driehoek met constante kromming buigt in de dwarsrichting mee en neemt dwarskracht op. Gebruik daarvoor quad4 of quad8. De laatste regels zijn dezelfde strook met grote rotaties (eindrotatie 0,59 rad).")),
    ("beam_frequencies", ("dynamics", "Eigenfrequenties van liggers", "Vrij opgelegde ligger en uitkraging.")),
    ("plate_frequencies", ("dynamics", "Eigenfrequenties van een vrij opgelegde plaat", "Tegen de plaattheorie van Kirchhoff.")),
    ("pinched_hemisphere", ("shells", "Halve bol met gat, puntlasten (MacNeal & Harder)", "De standaardtest voor dubbelgekromde schalen: R = 10, t = 0,04, gat van 18° bovenin, tegengestelde radiale lasten op de evenaar. Verplaatsing onder de last 0,0924 (geconvergeerd, Simo, Fox & Rifai 1989; MacNeal & Harder geven 0,094). Het net volgt lengte- en breedtegraden, zodat elke vierhoek vlak is: dan voldoet ook het vlakke quad4. Vergelijk LE3, waar de vierhoeken getordeerd zijn.")),
    ("pinched_cylinder", ("shells", "Cilinder met puntlasten tussen stijve schotten (MacNeal & Harder)", "R = 300, L = 600, t = 3, twee tegengestelde lasten midden op de cilinder: verplaatsing onder de last 1,8248·10⁻⁵. Een achtste model van 32 × 32 elementen; deze test convergeert langzaam (bij 16 × 16 nog 7 % te stijf).")),
    ("twisted_beam", ("shells", "Getordeerde ligger (MacNeal & Harder)", "Strook van 12 × 1,1 × 0,32, over de lengte 90° gedraaid, ingeklemd, eenheidslast op het eind in de twee richtingen: 5,424·10⁻³ en 1,754·10⁻³. Elk element is getordeerd. Met MITC4 binnen 1 % bij 8 × 48 elementen, met MITC9 al bij 2 × 12; het vlakke quad4 wijkt hier 10 à 17 % af en convergeert niet eenduidig, en staat daarom niet in de controles.")),
    ("nafems_fv2", ("dynamics", "NAFEMS FV2: dubbel kruis van staven", "Acht armen van 5 m (125 × 125 mm) onder 45°, scharnierend aan de uiteinden, trillend in hun vlak. De NAFEMS-waarden volgen uit Euler-Bernoulli: een arm die aan beide einden scharniert (11,336 Hz) of aan één einde is ingeklemd (17,709 Hz, zevenmaal). De rekenkern neemt ook de lengtestijfheid van de armen mee; die splitst de zeven gelijke frequenties tot 0,6 % uit elkaar. Tolerantie 1 %.")),
    ("nafems_fv16", ("dynamics", "NAFEMS FV16: uitkragende dunne plaat", "Vierkante plaat van 10 × 10 × 0,05 m, langs één rand ingeklemd. Zes eigenfrequenties tegen de NAFEMS-waarden, met quad4 en quad8; alle binnen 1 %.")),
    ("nafems_fv32", ("dynamics", "NAFEMS FV32: taps toelopende schijf", "Zes eigenfrequenties in het vlak.")),
    ("nafems_fv52", ("dynamics", "NAFEMS FV52: dikke plaat van volume-elementen", "Met drie starre bewegingen. Vergeleken met de NAFEMS-waarden en, op precies hetzelfde net, met de gepubliceerde uitkomsten van Altair OptiStruct.")),
    ("nafems_deep_beam", ("dynamics", "NAFEMS gedwongen trillingen, test 5: diepe ligger", "Eigenfrequentie, statische doorbuiging, stapbelasting (Newmark) en harmonische belasting bij resonantie met 2 % demping.")),
    ("sdof_and_spectrum", ("dynamics", "Responsspectrum van een raamwerk met twee verdiepingen", "SRSS, CQC en absolute som tegen een onafhankelijke handberekening.")),
    ("tendon_losses", ("concrete", "Voorspankracht langs een kabel", "Wrijving en wobble langs een parabolische kabel, en ankerslip, volgens de formule uit de OSMF-specificatie voor Tendons.")),
    ("prestressed_beam", ("concrete", "Voorgespannen ligger met parabolische kabel", "De krachten van de kabel op de ligger (ankerkrachten en omlenkkrachten) als knooplasten. De opbuiging moet die van de evenwichtsbelasting 8·P·f/L² zijn.")),
    ("shrinkage_table", ("concrete", "Krimp volgens EN 1992-1-1", "De nominale uitdrogingskrimp uit bijlage B.2 tegen alle waarden van tabel 3.2.")),
    ("rc_section", ("concrete", "Doorsnede van gewapend beton", "Rechthoekige doorsnede met wapening: momentcapaciteit met het parabool-rechthoekdiagram (vulling 17/21, zwaartepunt op 99/238 van de drukzone), dezelfde doorsnede met drukwapening en normaalkracht, de gescheurde elastische doorsnede en centrische druk. Dit is een bouwsteen voor toetsingen en de referentie voor de vezelberekening van staven verderop.")),
    ("long_term_losses", ("concrete", "Voorspanverliezen op lange termijn", "Relaxatie van voorspanstaal volgens 3.3.2 en het gezamenlijke verlies door kruip, krimp en relaxatie volgens formule (5.46). De controle is een uitgeschreven handberekening met dezelfde formules; een onafhankelijke bron is er niet bij gezocht.")),
    ("rc_beam", ("concrete", "Gewapend beton in een staaf", "Een staaf met een doorsnede uit een omtrek en wapeningsstaven (geometry Section met bars). Lineair telt de wapening mee naar verhouding van de elasticiteitsmoduli. In een fysisch niet-lineaire berekening krijgt elke vezel de wet van zijn materiaal: beton zonder trek, in druk naar keuze lineair, het parabool-rechthoekdiagram (3.1.7) of de kromme voor niet-lineaire berekeningen (3.1.5); staal elastisch-plastisch. Gecontroleerd: de doorbuiging met de getransformeerde doorsnede, de doorbuiging met de gescheurde stijfheid uit een handberekening, de doorbuiging uit het moment-krommingsdiagram van de doorsnede (arbeidsvergelijking), de grootste en kleinste rek in het midden, en de last bij grote doorbuiging tegen de momentcapaciteit. Beton heeft hier geen geheugen (ontlasten volgt dezelfde kromme), er is geen tension stiffening en geen grensrek: de rekken staan in het resultaat beam_fibre_strain en moeten door de gebruiker getoetst worden. De controle met de kromme van 3.1.5 ontbreekt; die wet is alleen op zijn raaklijn getest.")),
    ("prestressed_fibres", ("concrete", "Voorspanning in de vezelberekening", "Een kabel met aanhechting is een staaf in de doorsnede met een voorrek (uitbreiding prestrain op het materiaal): de rek van het staal als de ligger onvervormd is. De voorspanning werkt dan via de vezels en niet als belasting. Gecontroleerd: de opbuiging onder alleen voorspanning tegen de getransformeerde doorsnede (de doorsnede blijft in druk), het inwendige evenwicht, de doorbuiging bij drie lastniveaus tegen het moment-krommingsdiagram van de doorsnedemodule, en de last bij grote doorbuiging tegen de momentcapaciteit. Dit werkt alleen in een fysisch niet-lineaire berekening; in lineaire berekeningen blijven kabels belastingen (Tendon). Verliezen, wrijving en het kabelverloop langs de staaf zitten niet in de voorrek: die geeft de gebruiker per doorsnede op.")),
    ("catenary_level", ("cables", "Kettinglijn tussen twee even hoge steunpunten", "Een vrijwel onrekbare kabel die 10 % langer is dan de overspanning, slap gestart en met de exacte horizontale kracht op zijn overspanning getrokken. Doorhang, kabelkrachten en oplegreactie tegen de gesloten oplossing van de kettinglijn.")),
    ("cable_point_load", ("cables", "Kabel met eigen gewicht en een puntlast", "Het klassieke voorbeeld van Michalos en Birnstiel (1962): overspanning 304,8 m, twee kabeldelen, puntlast 35,586 kN. De referentiewaarden uit de literatuur zijn uit het geheugen aangehaald en konden vannacht niet online worden nagelezen; daarom is dezelfde toestand ook rechtstreeks uit de kettinglijnvergelijkingen opgelost, buiten de rekenkern om.")),
    ("stay_pretension", ("cables", "Tuikabel met voorspanning", "De onbelaste lengte volgt uit de opgegeven voorspanning (gemiddelde van de kabelkrachten aan beide einden). In een lineaire berekening is de kabel een staaf met de Ernst-modulus; die is vergeleken met de exacte kettinglijn bij een kleine verplaatsing van het anker, voor een strakke en een slappe kabel.")),
    ("span_by_span", ("staged", "Twee velden na elkaar gebouwd", "Fase 1: het eerste veld met zijn eigen gewicht. Fase 2: het tweede veld erbij, met alleen zijn eigen gewicht (self_weight_state). Fase 3: de tussensteun weg. De uitkomsten zijn de som van de fasen.")),
    ("temporary_prop", ("staged", "Ligger op een tijdelijke stempel", "Na het weghalen van de stempel moet de ligger precies de vrij opgelegde ligger zijn: de kracht in de stempel gaat terug de constructie in.")),
    ("free_creep_and_shrinkage", ("staged", "Vrije kruip en krimp van een uitkraging", "Statisch bepaald: de doorbuiging groeit met de factor 1 + φ, de krachten blijven gelijk, en de krimp verkort de ligger zonder krachten.")),
    ("restrained_shrinkage", ("staged", "Verhinderde krimp met relaxatie", "Een staaf die aan beide einden vastzit. De krimpkracht wordt door kruip afgebouwd. Vergeleken met een onafhankelijke oplossing van de integraalvergelijking van Volterra met 400 tijdstappen.")),
    ("made_continuous", ("staged", "Twee losse velden doorgaand gemaakt", "Twee vrij opgelegde velden onder eigen gewicht worden op dag 28 doorgaand gekoppeld. Door kruip groeit het steunpuntsmoment naar dat van de in één keer gebouwde ligger toe. Vergeleken met de oplossing van de integraalvergelijking van Volterra.")),
    ("composite_girder", ("staged", "Staal-betonligger met een later actieve plaat", "Een doorsnede uit delen (geometry Section) waarvan de betonplaat pas vanaf een latere Structural State meedoet (active_from). In de eerste fase draagt de staalligger het natte beton alleen, in de tweede werkt de latere belasting op de samengestelde doorsnede, met het beton gewogen naar de verhouding van de elasticiteitsmoduli. Daarnaast dezelfde ligger in het basismodel (zonder plaat), aan beide einden horizontaal vastgehouden ter hoogte van de onderflens: de staafas loopt door de oorsprong van de doorsnede en het zwaartepunt ligt daarboven, zodat er een horizontale oplegreactie ontstaat die met de krachtenmethode is nagerekend. De spanningen per deel van de doorsnede worden nog niet uitgevoerd; de snedekrachten van de fasen zijn opgeteld, elk om het zwaartepunt van de doorsnede die in die fase actief was.")),
    ("influence_lines", ("traffic", "Invloedslijnen van liggers", "Een eenheidslast loopt over een lijn van lastpunten; per lastpunt wordt het resultaat van die last alleen opgeslagen. Gecontroleerd: moment, dwarskracht en oplegreactie van de vrij opgelegde ligger op alle lastpunten, de wederkerigheid van Maxwell, het steunpuntsmoment van een ligger over twee velden, en de verdeling van een last tussen twee liggers volgens de hefboomregel (Load Plane met distribution single).")),
    ("influence_surface", ("traffic", "Invloedsvlak van een plaat", "Lastpunten op het raster van een rijbaan (Carriageway) op een vrij opgelegde vierkante plaat van schaalelementen. De last gaat via de vormfuncties van het element onder het punt naar de knopen. Gecontroleerd: het aantal lastpunten, de doorbuiging onder een puntlast in het midden (Timoshenko), de som van de oplegreacties voor elk lastpunt en de wederkerigheid.")),
    ("traffic_one_lane", ("traffic", "Verkeer op één rijstrook", "Belastingmodel 1 van EN 1991-2 als gegevens: een tandemstelsel van 2 x 300 kN en 9 kN/m² op een strook van 3 m. Op één veld is het grootste veldmoment exact na te rekenen. Op twee velden zijn het steunpuntsmoment en het veldmoment vergeleken met de analytische invloedslijn; de gelijkmatige last staat alleen waar hij ongunstig werkt. De rekenkern neemt de invloedslijn lineair tussen de lastpunten, wat bij een raster van 0,5 m op een veld van 10 m een halve procent te laag uitkomt: kies het raster (spacing) fijn genoeg voor de kortste overspanning.")),
    ("traffic_lanes", ("traffic", "Rijstroken over de breedte", "Een dek op twee randliggers, dwars verdeeld met de hefboomregel, zodat de ongunstigste strookindeling met de hand volgt: strook 1 tegen de belaste ligger, dan 2 en 3, en de restbreedte aan de andere kant. Gecontroleerd voor een breedte van 10 m en van 10,2 m (geen veelvoud van de stap), voor gemarkeerde stroken met een vluchtstrook, en voor een losse as die overal mag staan (placement anywhere). Ook de opgeslagen maatgevende plaatsing (configurations) is nagekeken. De rekenkern zoekt de indeling per uitkomst met dynamisch programmeren over de breedte.")),
    ("combinations", ("traffic", "Combinaties en omhullenden", "Een Combination met een factorbereik of een of-of heeft per uitkomst een maximum en een minimum, met de maatgevende factoren erbij; een Envelope geeft de uitersten over zijn leden. Gecontroleerd op een ligger over twee velden: factorbereiken (permanent 0,9 of 1,35, veranderlijk 0 tot 1,5 per veld), of-of tussen twee belastingen, verkeer als term (neemt zijn maximum of minimum) en een omhullende van een geval, een gewone som en een combinatie met keuzes. De uitkomsten staan in een eigen bestand (…_combinations.smr). Scaled Modes als term of lid worden nog niet gerekend.")),
    ("free_loads", ("traffic", "Vrije lasten op een Load Plane", "Vrije punt-, lijn- en vlaklasten van een belastingsgeval worden bij het rekenen over de elementen van hun Load Plane verdeeld, op dezelfde manier als de eenheidslast van een invloedslijn: een lijn in stukken van hoogstens 0,25 m, een vlak in cellen van ongeveer 0,25 m. Gecontroleerd op twee liggers (hefboomregel, evenwicht, een lineair verlopende vlaklast) en op een plaat, waar een vrije vlaklast hetzelfde moet geven als dezelfde last als Shell Face Load. Vrije temperatuurlasten worden niet toegepast.")),
    ("traffic_state", ("traffic", "De maatgevende verkeersstand als belastingsgeval", "Een omhullende zegt welke uitkomst het grootst is, niet welke krachten er dan in de rest van de constructie staan. Een Analysis Case met de uitbreiding <i>osmf_solver.traffic_state</i> neemt de maatgevende plaatsing van één uitkomst (welke grootheid, welk element, welke plaats, welk uiterste) uit een gerekend verkeersgeval en zet die als gewone belasting op het model: de tandemstelsels op hun plaats, de gelijkmatige last op de delen van de stroken waar hij ongunstig werkt. Het geval wordt lineair statisch gerekend. Gecontroleerd: de uitkomst van het geval is precies het maximum van de omhullende (op 10⁻¹³), en de som van de reacties is de handmatig opgetelde verkeerslast, voor een ligger op een vrij te verdelen breedte, gemarkeerde stroken en twee velden.")),
    ("shell_to_shell", ("submodel", "Fijne schalen in een grof schaalmodel", "Een uitkraging als grof model van quad8-schalen, en van het middenstuk een fijn model van quad4-schalen. De knopen op de twee sneden krijgen de verplaatsingen en rotaties van het grove model op hun plaats.")),
    ("beam_to_shell", ("submodel", "Schalen in een staafmodel", "Dezelfde uitkraging als staven. De snedeknopen van het schaalmodel liggen tot een halve meter van de staafas en volgen de staaf met een vlak blijvende doorsnede: de verplaatsing van de as plus de rotatie maal de afstand.")),
    ("beam_to_solid", ("submodel", "Volume-elementen in een staafmodel", "Als de vorige, met een lokaal model van hex8-elementen. Volumeknopen krijgen alleen verplaatsingen opgelegd.")),
    ("rivet_rows", ("rivets", "Klinknagelrijen als veren", "Stap 1 van het analytische model: ply, strips en klinknagels als veren in een rij, met de stijfheden van Maljaars e.a. (2024). De uitkomst is het deel van de kracht dat de eerste rij overdraagt. De rekenkern geeft exact de oplossing van het veersysteem. Tegen de paper: de volumemodellen geven 0,59 en 0,55, het analytische model over de halve breedte 0,51 en 0,49; de eenvoudige rij zit daar tussenin.")),
    ("hole_in_strip", ("rivets", "Strip met een open gat", "De spanningsconcentratie bij een gat, K<sub>t,hole</sub>, op de netto doorsnede. Een halve strip van quad8-schalen met een net dat naar het gat toe verfijnt.")),
    ("pin_loaded_hole", ("rivets", "Gat belast door een pen", "Eén rij klinknagels zonder wrijving en zonder klemkracht, zoals de extra modellen van tabel 5 in de paper. De pen is elastisch en raakt het gat via veren met gedrag <i>compression_only</i> langs de straal. Het model is vlak (vlakspanning): de buiging van de klinknagel over de dikte en de strips zitten er niet in, de volumemodellen van de paper hebben die wel. Daarom is de toegestane afwijking hier 12 %.")),
    ("riveted_web", ("rivets", "Lijfplaatstuik als platen met klinknagels als veren", "Het lijf van detail 1 uit de paper: de lijfplaat van 5 mm en de twee strips samen als één plaat van 24 mm, tien klinknagels als veren in x en y. Dit is het model dat de paper in de conclusies aanbeveelt om de krachtsverdeling beter te schatten. De eerste rij draagt 0,58, tegen 0,59 in het volumemodel van de paper.")),
    ("riveted_joint_solid", ("rivets", "Lijfplaatstuik als volumemodel met klemkracht en wrijving", "Eén kolom klinknagels van het lijf van detail 1, als achtste model zoals in de paper: halve plaatdikte, één strip, halve breedte van de steek. De klinknagels worden afgekoeld tot de klemspanning 94 MPa is, daarna wordt de plaat tot 200 MPa belast, ontlast tot 80 MPa (R = 0,4) en tot nul (R = 0). Tussen de platen is μ = 0,05, tussen klinknagel en platen 0,3. De omtrekspanning is de grootste hoofdspanning aan de rand van het gat in de eerste rij; de variatie is het verschil tussen belast en ontlast in dezelfde knoop. De paper rekent het hele lijf met de flens en een veel fijner net; hier is het één kolom met een grof net van hex8-elementen (24 elementen om het halve gat). Met 40 elementen om het halve gat komt de variatie op 878 MPa: 5 % onder het analytische model van de paper en 17 % onder het volumemodel van de paper. Eén kolom met symmetrievlakken is dezelfde aanname als in het analytische model; in het hele lijf draagt de maatgevende klinknagel meer dan gemiddeld.")),
    ("riveted_joint_solid_2", ("rivets", "Hetzelfde volumemodel voor het lijf van detail 2", "Plaat 6 mm, strips 10 mm, klinknagels 26 mm op 45 en 125 mm, klemspanning 91 MPa. Zelfde opzet en zelfde grove net als bij detail 1. Beide details liggen 7 tot 10 % onder het analytische model van de paper; met een fijner net wordt dat ongeveer 5 %.")),
    ("pin_loaded_flange", ("rivets", "Eerste rij van de flenzen als pennen", "De extra modellen van tabel 5 in de paper voor de flenzen: alleen de eerste rij klinknagels, zonder wrijving en zonder klemkracht. Hier is de ply van de flens zelf gemodelleerd, met zijn echte breedte en randen (detail 1: vijf gaten in de rij, symmetrievlak op y = 0 en een vrije rand op 590 mm; detail 2: één gat op 55 mm van de vrije rand, symmetrievlak bij het lijf op 250 mm), als membraan van quad8-elementen met een O-net om elk gat en een elastische pen die via veren met gedrag <i>compression_only</i> drukt. K<sub>t,pin</sub> is de grootste hoofdspanning aan de rand van het maatgevende gat gedeeld door de spanning op de netto doorsnede met de w van tabel 3. Detail 1 komt 8 % onder het volumemodel van de paper uit, zoals de lijven. Detail 2 komt 23 % lager uit (9,2 tegen 11,9). Dat ligt niet aan het net (met een fijner net 9,2), en niet aan het vlakke model: een volumemodel van een strip met één klinknagel, strips en kop geeft 8,1, tegen 8,2 tot 8,5 als membraan (grof en fijn net). Het verschil met de paper is niet verklaard; het groeit met w/r (detail 2 heeft w/r = 9,6, de andere details 3,8 tot 5,6).")),
    ("riveted_flange", ("rivets", "Flenzen als platen met klinknagels als veren", "Het model dat de paper aanbeveelt om de krachtsverdeling te schatten, nu voor de flenzen met verspringende klinknagels in meerdere kolommen. Ply en strips (beide kanten samen) zijn membranen van quad8-elementen op een net van 10 mm; de strips hebben hun echte omtrek uit figuur 10 en 12 (bij detail 1 een buitenstrip van 12 mm over de hele breedte, een binnenstrip van 12 mm onder het lijf met een schuine rand en een van 14 mm erboven; bij detail 2 een strip van 244 mm met een schuin afgesneden einde). De klinknagels zijn veren met de stijfheid van Maljaars e.a. (2024). Bij detail 2 telt elke klinknagel als een eigen rij (optie B van de paper), de eerste rij is de klinknagel op 500 mm. Uitkomst: 0,38, 0,15 en 0,18 tegen 0,35, 0,13 en 0,16 in de volumemodellen van de paper: 8, 17 en 10 % hoger, dus steeds aan de veilige kant. Met een net van 5 of 20 mm verandert de uitkomst minder dan 2 %. Het model heeft geen wrijving (die draagt bij μ = 0,05 ongeveer 7 % van de kracht buiten de klinknagels om) en geen gaten. De toegestane afwijking van 10 % is dezelfde als bij het lijf; bij de brede flens van detail 2 haalt het plaatmodel die niet.")),
    ("line_rocker", ("bearings", "Lijntaats onder verticale en horizontale last", "Een cilindrisch bovendeel (R = 600 mm, 120 mm breed) op een vlakke onderplaat, als plak van volume-elementen in vlakke rek, met vlakcontact en wrijving μ = 0,2 en een aanslag met 1 mm speling. Belastingsgeschiedenis: eerst V, dan H = 0,1 V (blijft kleven), dan H = 0,3 V (schuift tot de aanslag), dan H weer weg. Gecontroleerd: de contactbreedte en de piekdruk tegen Hertz voor lijncontact, de spanning σ<sub>z</sub> op de as op diepte b tegen McEwen, de breedte van de kleefzone bij H = 0,1 V tegen Cattaneo (c/b = √(1 − H/μV)), de wrijvingskracht, de kracht in de aanslag en de blijvende verschuiving. De grootste Von Mises-spanning onder het oppervlak is een vergelijking en geen strikte validatie: de oplossing van McEwen geldt voor een oneindig half vlak, de lichamen hier zijn eindig.")),
    ("line_rocker_rolling", ("bearings", "Lijntaats die rolt", "Hetzelfde bovendeel, met een opgelegde rotatie θ = 0,01 van de bovenkant, gerekend met grote verplaatsingen en verschuivend contact. Een rollend cilindrisch deel verplaatst zijn contactpunt R·θ, zijn bovenkant h·θ, en geeft een terugdraaiend moment V·(R − h)·θ. Die drie zijn gecontroleerd, en dat er bij rollen geen wrijvingskracht nodig is. Het moment is 2,5 % lager dan de starre kinematica: het bovendeel vervormt. De rotatie staat op een masterknoop die star met de bovenkant gekoppeld is; dat een opgelegde verplaatsing van een masterknoop zijn gekoppelde knopen meeneemt, is daarmee ook getoetst.")),
    ("roller_bearing", ("bearings", "Stalen roloplegging met twee afgeplatte rollen: contactdruk", "Twee rollen met R = 150 mm, aan de zijkanten afgeplat, tussen een onderplaat en een bovenplaat. De bovenplaat hangt aan een masterknoop die star met de bovenzijde gekoppeld is, zodat de last als een stijf bovendeel inleidt. Per contact (vier stuks) zijn contactbreedte en piekdruk vergeleken met Hertz voor een cilinder op een vlak, en de verdeling van de last over de twee rollen met evenwicht.")),
    ("roller_bearing_rolling", ("bearings", "Roloplegging die verschuift", "Dezelfde oplegging met een horizontale verplaatsing van de bovenplaat van 10 mm in tien stappen, met grote verplaatsingen en verschuivend contact. Een rol zonder slip rolt met zijn middelpunt de halve verplaatsing mee en draait u/(2r). Gecontroleerd: de verplaatsing en rotatie van de rollen, en dat de horizontale kracht klein blijft (alleen rolweerstand door de vervorming).")),
    ("spherical_pivot", ("bearings", "Punttaats: bolvormig deel in een kom", "Een bolvormig bovendeel (R<sub>1</sub> = 200 mm) in een kom (R<sub>2</sub> = 220 mm) onder V = 1000 kN. Onder een verticale last is het probleem rotatiesymmetrisch; het model is daarom een sector van 5° van volume-elementen, met elementen van 0,5 mm in het contact. In het vlak y = 0 houden opleggingen de sector vast, in de andere snede Ground Springs in de omtreksrichting (een scheve oplegging zoals de specificatie die voorschrijft, [N3]). Hertz voor bijna passende bollen gebruikt de vervangende straal R = R<sub>1</sub>R<sub>2</sub>/(R<sub>2</sub> − R<sub>1</sub>) = 2,2 m. Gecontroleerd: de straal van het contactvlak, de piekdruk en het evenwicht. Hertz geldt voor een contactvlak dat klein is ten opzichte van de stralen; hier is a/R<sub>1</sub> ongeveer 0,12.")),
    ("spherical_pivot_shear", ("bearings", "Punttaats onder een horizontale kracht: kleven en slippen", "Dezelfde taats als half model met een symmetrievlak (elementen van 3 mm), eerst V = 1000 kN, daarna H = 100 kN met wrijving μ = 0,2. H is kleiner dan μV, dus de taats schuift niet, maar aan de rand van het contact slipt het wel: volgens Cattaneo (1938) en Mindlin (1949) kleeft alleen een cirkel met straal c = a(1 − H/μV)<sup>1/3</sup>. De bovenkant mag in het vlak van H draaien, zodat H geen moment op het contact zet. De halve breedte van de kleefzone langs H is een vergelijking buiten de aannames van Mindlin (twee halve ruimten): hier ligt een bolle bol in een holle kom met a/R<sub>1</sub> = 0,12, en de kleefzone schuift naar de voorkant op; c/a komt op 0,68 tegen 0,79, buiten de tolerantie van een halve knoopafstand. Bij de lijntaats (a/R = 0,01) klopt dezelfde rekenkern binnen 3 % met Cattaneo. Verder gecontroleerd: het evenwicht in beide richtingen.")),
    ("lap_joint", ("cbfem", "Overlapverbinding met hoeklassen (IDEA 4.1)", "Twee platen van 20 mm op elkaar, twee langslassen a = 3 mm van 150 mm (benchmark P150), en een tweede model met één dwarslas van 150 mm op platen van 10 mm (T150). Trek in de bovenste plaat tot de las 5 % plastische rek heeft. Componentenmethode: richtingsmethode, 187 kN en 114 kN.")),
    ("angle_joint", ("cbfem", "Twee hoekstalen gelast op een knoopplaat (IDEA 4.2)", "Twee L80x10 rug aan rug op een plaat van 10 mm, elk met een las a = 3 mm langs de hiel en langs de teen, 200 mm lang. De kracht werkt in het zwaartepunt van de hoekstalen, dus dichter bij de hiellas: die las vloeit eerst. De componentenmethode (499 kN) neemt aan dat beide lassen gelijk dragen; het boek vindt met CBFEM 457 kN.")),
    ("fin_plate", ("cbfem", "Schotplaat op een kolomflens, buiging in het vlak (IDEA 4.3)", "Een plaat 175 x 15 mm met een dubbele hoeklas a = 3 mm op de flens van een HEB400, belast door een moment in het vlak van de plaat. Componentenmethode met plastische spanningsverdeling in de las: 11,6 kNm.")),
    ("beam_to_column", ("cbfem", "Ligger rondom gelast op een kolom met verstijvingen (IDEA 4.4)", "Een IPE270 rondom gelast (a = 3 mm) op een HEB400 met verstijvingen 10 x 140 mm tegenover de flenzen, belast door een dwarskracht op 200 mm van de kolom. Componentenmethode 239 kN.")),
    ("plate_to_box", ("cbfem", "Plaat op een onverstijfde kokerwand (IDEA 4.5)", "Een plaat 190 x 5 mm dwars op een koker 200 x 200 x 5 mm, met een dubbele hoeklas a = 3 mm, getrokken. De zijwanden van de koker zijn stijf en trekken de kracht naar de uiteinden van de plaat; daar vloeit de plaat zelf het eerst (5 % rek bij ongeveer 43 kN). EN 1993-1-8 4.10 rekent met een effectieve breedte van 2 t<sub>w</sub> + 5 t<sub>f</sub> = 35 mm voor de las én voor de plaat: de plaat over die breedte geeft 41 kN, de lassen 53 kN (de waarde in het boek, dat alleen de las neemt). De vergelijking met 41 kN is geen strikte validatie, want de effectieve breedte is een vereenvoudiging. IDEA StatiCa komt op 50 kN; met een grover net vlakt de rekpiek aan de plaateinden af.")),
    ("t_stub", ("cbfem", "T-stuk met twee bouten op trek (IDEA 5.1)", "Een gelast T-stuk met een flens van 20 mm en twee bouten M24 8.8 op een starre ondergrond (de helft van een symmetrisch paar). Contact tussen flens en ondergrond geeft de wrikkracht. Componentenmethode (mode 1, volledig vloeien van de flens) 174 kN.")),
    ("splice", ("cbfem", "Dubbele stuik met drie bouten (IDEA 5.2)", "Een plaat 200 x 10 mm tussen twee stuikplaten van 10 mm, drie bouten M16 8.8 naast elkaar per kant, elke bout met twee snedevlakken. Stuik in de middelste plaat is maatgevend: 3 F<sub>b,Rd</sub> = 256 kN.")),
    ("slip_resistant_splice", ("cbfem", "Voorgespannen stuik, glijvast (IDEA 5.6)", "Dezelfde opbouw met een plaat van 12 mm, stuikplaten van 20 mm en drie voorgespannen bouten M20 8.8 per kant, wrijvingsgetal 0,5. De verbinding bezwijkt als de eerste bout glijdt: 329 kN.")),
    ("end_plate_splice", ("cbfem", "Kopplaatstuik van een HEA300 onder moment en dwarskracht (IDEA 5.5)", "Twee kopplaten van 40 mm met vier bouten M24 8.8, gerekend als de helft van de symmetrische stuik op een star vlak. De 95 kNm van het boek is de buigweerstand met alleen trek in de bouten, het drukpunt in het midden van de flens (EN 1993-1-8 6.2.7). Onder een zuiver moment komt dit model op 121 kNm: de dikke platen blijven vrijwel recht en drukken op hun onderrand, 20 mm onder de flens, zodat de hefbomen groter zijn. Met de dwarskracht op 320 mm (de verhouding M/V van het boek) delen de vier bouten de afschuiving en geeft de interactie van tabel 3.4 voor de bovenste rij 72 kNm; met de hefbomen van het boek is dat 75 kNm. IDEA StatiCa haalt onder die dwarskracht 94 kNm, dus de trekbouten dragen daar weinig afschuiving. Dit voorbeeld is niet gereproduceerd; het verschil zit in hoe de dwarskracht over de bouten gaat.")),
    ("portal_eaves_welded", ("cbfem", "Gelaste hoekverbinding van een portaal (IDEA 9.1)", "Een IPE330 gelast op een HEB260 die eindigt bij de bovenflens van de ligger, met verstijvingen 10 x 160 mm. Dwarskracht op 1 m van de kolom. Het kolomlijf op afschuiving is volgens de componentenmethode maatgevend: 155 kNm. Dit model komt niet verder dan 118 kNm: daar vormt zich een mechanisme in het paneel en stijgt de last niet meer. De reden is het schaalmodel. Het kolomlijf loopt tussen de middenvlakken van de flenzen en heeft als afschuifoppervlak t<sub>w</sub> (h − t<sub>f</sub>) = 2425 mm²; het gewalste profiel heeft A<sub>vc</sub> = 3759 mm², met de afrondingen en een deel van de flenzen. Met het oppervlak van het schaalmodel geeft dezelfde regel (6.2.6.1, het lijf plastisch op afschuiving plus de raamwerking van flenzen en verstijvingen) 118 kNm. IDEA StatiCa haalt 154 kNm en moet het paneel dus anders modelleren; hoe staat niet in het boek. Hetzelfde verschil zit in de stijfheid van voorbeeld 10.1.")),
    ("base_plate_compression", ("cbfem", "Voetplaat onder een HEB240 op druk (IDEA 8.1)", "Een kolom HEB240 rondom gelast (a = 8 mm) op een voetplaat van 20 mm op beton C20/25 met ondergieting. Het beton is een bed van veren die alleen druk opnemen (Winkler, E<sub>c</sub> / 250 mm). De betoncontrole is die van het boek (3.9.2): de drukkracht gedeeld door het effectieve oppervlak, de doorsnede van de kolom vergroot met c = t &#8730;(f<sub>y</sub> / 3 f<sub>jd</sub>) = 34 mm en beperkt tot waar het beton gedrukt wordt, tegen f<sub>jd</sub> = 26,8 MPa. Bij zuivere druk is dat per definitie de regel van de componentenmethode (1701 kN); wat het model toetst is dat kolom, lassen en plaat niet eerder bezwijken (de lassen pas bij ongeveer 2100 kN).")),
    ("portal_eaves_bolted", ("cbfem", "Geboute portaalhoek met verlengde kopplaat (IDEA 9.2)", "Een IPE330 met een kopplaat van 15 mm (450 x 200 mm, vijf boutrijen M24 8.8) tegen een HEB300 met verstijvingen van 15 mm, en een schot van 10 x 90 mm op het verlengde deel. Contact tussen kopplaat en kolomflens, de bouten als veren tussen de gaten. Waar het boek niets zegt is aangenomen dat de kolom eindigt bij de bovenkant van de kopplaat en het schot rechthoekig is. De componentenmethode geeft 204 kNm (paneel op afschuiving), IDEA StatiCa 199 kNm met de bouten op 89 %. Met het standaardnet van IDEA (8 elementen over de hoogte van een staaf, 16 over de kopplaat) stopt dit model eerder, bij ongeveer 168 kNm, door 5 % rek in een plaat; de bouten van de bovenste rij staan dan op 83 %. Met een fijner net haalde eerder een bout van de bovenste rijen 100 % bij 167 kNm. Beide wijzen op een kopplaat die in dit model meer buigt dan in IDEA StatiCa; het verschil (−18 %) is nog niet verklaard.")),
    ("eaves_stiffness_welded", ("cbfem", "Stijfheid van een gelaste hoekverbinding (IDEA 10.1)", "Een IPE400 gelast op een HEB300 zonder verstijvingen (flenslassen 9 mm, lijflassen 5 mm), de kolom 150 mm boven de ligger. Eerst tot de grens (5 % rek), dan een tweede berekening tot 123 kNm (2/3 van de 185 kNm van de componentenmethode) voor de secantstijfheid. De rotatie van de verbinding is die van de liggerdoorsnede op één liggerhoogte van de kolom minus de rotatie van de kolomdoorsnede op één kolomhoogte onder de ligger, beide gecorrigeerd voor de elastische buiging van dat stuk staaf. Wat overblijft is de vervorming van het paneel, het kolomlijf en de lassen: de verbinding van EN 1993-1-8. De componentenmethode geeft S<sub>j,ini</sub> = 74,3 MNm/rad; de coëfficiënten k<sub>i</sub> zijn benaderingen, daarom een marge van 20 %. De weerstand (174 kNm tegen 185 kNm) klopt; de stijfheid niet: dit model komt op 47 MNm/rad. Een deel daarvan zit in het schaalmodel zelf: het kolomlijf heeft als afschuifoppervlak alleen t<sub>w</sub> (h − t<sub>f</sub>) = 3091 mm², het gewalste profiel A<sub>vc</sub> = 4743 mm² (met de afrondingen). Dat alleen brengt de componentenmethode al naar 58 MNm/rad. De rest is nog niet verklaard; de manier waarop de rotatie gemeten wordt is de eerste kandidaat.")),
    ("eaves_capacity_welded", ("cbfem", "Rotatiecapaciteit van een gelaste hoekverbinding (IDEA 11.1)", "Een HEB260 gelast op een HEB300 zonder verstijvingen (flenslassen 11 mm, lijflassen 6 mm). De berekening loopt tot 15 % plastische rek in de platen (de lassen blijven op 5 %). EN 1993-1-8 6.4.3 zegt dat zo'n verbinding minstens 15 mrad kan roteren; dat is een ondergrens, geen waarde om op uit te komen. IDEA StatiCa vindt 68,6 mrad bij 135 kNm. De kolom is aangenomen 200 mm boven de ligger door te lopen, zoals in 11.2.")),
    ("minor_axis_end_plate", ("cbfem", "Verlengde kopplaat op het lijf van een kolom (IDEA 5.3)", "Een IPE240 met een verlengde kopplaat van 18 mm en zes bouten M16 8.8 op het lijf van een HEB300 (zwakke as), S235. Moment met het verlengde deel op trek. Componentenmethode (kolomlijf op buiging, Steenhuis e.a. 1998) 32 kNm, IDEA StatiCa 32,4 kNm. Waar het boek niets zegt is aangenomen dat de kolom 1 m boven en onder de ligger is ingeklemd. In dit model haalt de bovenste boutrij tegelijk 100 % en het kolomlijf bijna 5 % rek.")),
    ("rhs_end_plate_splice", ("cbfem", "Kopplaatstuik van een kokerprofiel (IDEA 5.4)", "Twee kokers 250 x 150 x 16 (S355) met kopplaten van 10 mm en zes bouten M20 8.8, buiging om de sterke as met de dwarskracht van de proef (M/V = 1 m). Componentenmethode 69 kNm, IDEA StatiCa 65 kNm, proef 95 kNm (met gemeten vloeigrens). Dit model komt op ongeveer 51 kNm: de bouten van de tweede rij halen 100 % door wrikwerking van de dunne kopplaat. Een kopplaat van 10 mm met bouten M20 wrikt sterk, en hoe groot de wrikkracht is hangt af van hoe de bout de plaat vasthoudt. Met een ring die de kracht over de plaat verdeelt in plaats van een stijve ring wordt het 42 kNm met de plaat maatgevend. Dit voorbeeld is niet gereproduceerd; het verschil zit in de wrikkracht.")),
    ("block_shear", ("cbfem", "Blokscheuren van een knoopplaat (IDEA 5.7)", "Een knoopplaat met een groep bouten op afschuiving, belast tot een blok plaat uitscheurt. Referenties: het plastische blok A<sub>gv</sub> f<sub>y</sub>/√3 + A<sub>nt</sub> f<sub>y</sub> = 544 kN (zelf afgeleid), EN 1993-1-8:2005 457 kN, prEN 1993-1-8:2020 496 kN, IDEA StatiCa 541 kN. De uitkomst hangt hier sterk af van hoe de bout in het gat zit. Met een stijve ring om elk gat (zoals in de andere voorbeelden) houdt de plaat rond het gat te veel vast en komt het model op ongeveer 730 kN; met de bout alleen tegen de gatrand (veren die alleen druk opnemen) komt de rek zo geconcentreerd aan de gatrand dat de 5 % al bij ongeveer 365 kN valt. De waarheid ligt ertussen; geen van beide is gereproduceerd. Voor blokscheuren is een fijner net rond de gaten en een bout-gatcontact nodig.")),
    ("four_bolts_in_row", ("cbfem", "Vier bouten naast elkaar in een kopplaat (IDEA 5.8)", "Een verlengde kopplaat 540 x 350 x 20 mm met vier rijen van vier bouten M20 8.8, S450, buiging met dwarskracht (M/V = 3 m). IDEA StatiCa 389 kNm (bouten, met wrikwerking); de proef (Samaan e.a. 2017) 470 kNm en het onderzoeksmodel 461 kNm zijn met gemeten sterkten en zonder partiële factoren, de gewijzigde componentenmethode geeft 251 kNm. Geen van deze waarden is een strikte validatie. Dit model komt op ongeveer 330 kNm: de buitenste bouten van de bovenste rij halen 100 %. De binnenste bouten dicht bij het lijf dragen meer dan de buitenste, zoals in het boek.")),
    ("slender_column_web", ("cbfem", "Plooien van een slank kolomlijf (IDEA 6.2)", "Een IPE600 gelast op een samengestelde kolom met een lijf van 800 x 4 mm, verstijvingen van 19 mm. Het kolompaneel plooit op afschuiving. De weerstand volgt bijlage B van EN 1993-1-5: het plastische moment M<sub>ult,k</sub> uit de niet-lineaire berekening (5 % rek), het kritieke moment M<sub>cr</sub> uit de knikanalyse, en ρ uit de knikkromme. M<sub>cr</sub> klopt met RFEM (195 kNm) en de componentenmethode (210 kNm), M<sub>ult,k</sub> met IDEA StatiCa (285 kNm). De weerstand komt op ongeveer 175 kNm; IDEA StatiCa vindt 189 kNm met dezelfde procedure, RFEM met een GMNIA 200 kNm en de componentenmethode 220 kNm. Die twee rekenen met de volledige plooisterkte van het lijf na het kritieke punt (postkritisch), wat de procedure van bijlage B niet doet; zij zijn dus geen strikte validatie van deze procedure.")),
    ("slender_web_stiffener", ("cbfem", "Plooien van een dunne verstijving (IDEA 6.3)", "Een gelaste ligger-kolomverbinding met een verstijving van 3 mm tegenover de drukflens, die plooit. Procedure als 6.2. M<sub>cr</sub> met RFEM 260 kNm, M<sub>Rd</sub> met RFEM (GMNIA) 290 kNm; IDEA StatiCa 594 en 304 kNm. De knikanalyse is ook gedaan voor verstijvingen van 4, 5 en 6 mm, tegen de waarden van IDEA StatiCa (511, 874 en 1346 kNm); die liggen 5 tot 6 % hoger, wat past bij het iets stijvere schaalmodel van de verbinding.")),
    ("shs_t_joint", ("cbfem", "T-verbinding van kokerprofielen (IDEA 7.2.2)", "Een koker 200/6,3 met een diagonaal 70/8 haaks erop, S275, op druk. Bij kokerverbindingen geldt naast 5 % rek een vervormingsgrens: 3 % van de breedte van de koker als indrukking van de wand (osmf_solver.limit deformation). Bij deze kleine diagonaal (β = 0,35) geeft die grens de weerstand: ongeveer 52 kN, tegen 65,9 kN volgens de bezwijkvormmethode (EN 1993-1-8 7.5, bezwijken van de wand) en 63 kN in IDEA StatiCa. De methode van EN 1993-1-8 is gekalibreerd op proeven; een schaalmodel zonder afrondingen in de hoeken en met de las in het middenvlak is weker in de wand. Dit voorbeeld is niet gereproduceerd (−21 %).")),
    ("shs_x_joint", ("cbfem", "X-verbinding van kokerprofielen (IDEA 7.2.3)", "Dezelfde koker met diagonalen 140/12,5 boven en onder, op druk: de kracht gaat door de koker heen. Hier geeft 5 % rek in de zijwanden de weerstand: ongeveer 115 kN, tegen 130,6 kN volgens de bezwijkvormmethode en 131,6 kN in IDEA StatiCa (−12 %). Ook hier is het schaalmodel zonder afrondingen in de hoeken weker in de zijwanden.")),
    ("rhs_on_i_chord", ("cbfem", "Koker gelast op een I-profiel (IDEA 7.4)", "Een koker 140 x 70 x 10 rondom gelast (a = 10 mm) op de flens van een IPE270, S235, op druk. Bezwijkvormmethode (EN 1993-1-8 7.6, vloeien van het lijf van het I-profiel over b<sub>w</sub> = 266 mm): 413 kN; IDEA StatiCa 431 kN. Met het standaardnet van IDEA klopt dit model binnen 2 %. Met een net van 10 mm komt de 5 % rek eerder (364 kN): de rek is netafhankelijk, het standaardnet hoort bij de methode.")),
    ("base_plate_strong_axis", ("cbfem", "Voetplaat onder normaalkracht en moment, sterke as (IDEA 8.2)", "De voetplaat van 8.1 met vier ankers M20 8.8 onder N = −853 kN en een moment om de sterke as. Elk pakket rekent eerst de normaalkracht en dan het moment erbij (een reeks). Het moment waarbij de betondruk σ = N/A<sub>eff</sub> gelijk wordt aan f<sub>jd</sub> volgt door interpolatie. Componentenmethode 103 kNm; IDEA StatiCa bij 100 kNm een benutting van het beton van 99,5 %.")),
    ("base_plate_weak_axis", ("cbfem", "Voetplaat onder normaalkracht en moment, zwakke as (IDEA 8.3)", "Dezelfde voetplaat onder N = −708 kN en een moment om de zwakke as. Componentenmethode 73 kNm; IDEA StatiCa bij 73 kNm ankers 97,5 %, lassen 99,2 %, beton 85,7 %. Dit model stopt bij ongeveer 71 kNm op de lassen (100 %, IDEA StatiCa 99,2 %), met het beton op 94 %: de weerstand klopt met de componentenmethode (−3 %). De ankers dragen hier ongeveer 63 kN, de helft van de 138 kN van IDEA StatiCa. Bij buiging om de zwakke as ligt de trekzijde van de plaat buiten de flensranden en hangt de ankerkracht sterk af van hoe stijf die uitstekende plaatrand is en waar het beton drukt; dat verschil is niet verklaard en de vergelijking met IDEA StatiCa is geen validatie. De ankers worden hier gecontroleerd op hun staalsterkte; de betonuitbraak van EN 1992-4 zit niet in het model.")),
    ("base_plate_stiffness", ("cbfem", "Stijfheid van een kolomvoet (IDEA 10.3)", "De kolomvoet HEB240 van de proeven van MERLION (Bajer e.a. 2014) onder N = −400 kN en een groeiend moment. De proef geeft een beginstijfheid van 10 MNm/rad, de componentenmethode 29 MNm/rad, IDEA StatiCa (uit de figuur) ongeveer 14 MNm/rad. Dit model is veel stijver: ongeveer 69 MNm/rad bij 40 kNm. Onder deze grote drukkracht blijft de plaat bij kleine momenten vrijwel helemaal op het beton, en dan bepaalt de stijfheid van de betonveren de rotatie. Hier is dat een Winkler-bed van E<sub>c</sub>/0,25 m; het boek geeft voor IDEA StatiCa een bed dat afhangt van het effectieve oppervlak en de hoogte van het blok (formule 3.9.2), en de proef heeft ook de ondergieting en het scheuren van het beton. Dit voorbeeld is niet gereproduceerd; voor de stijfheid van kolomvoeten moet de beddingsconstante worden overgenomen.")),
    ("eaves_stiffness_bolted", ("cbfem", "Stijfheid van een geboute hoekverbinding (IDEA 10.2)", "De geboute hoekverbinding van 9.2 op een HEB200, bouten M24 8.8. Componentenmethode: M<sub>j,Rd</sub> = 107 kNm (kolompaneel op afschuiving), S<sub>j,ini</sub> = 40,2 MNm/rad; IDEA StatiCa 105 kNm en 39,7 MNm/rad. De weerstand klopt (−7 %). De stijfheid niet: dit model is ongeveer 40 % weker. Net als in 10.1 heeft het kolompaneel van het schaalmodel een kleiner afschuifoppervlak dan het gewalste profiel, en dat telt in de stijfheid volledig door.")),
    ("eaves_capacity_bolted", ("cbfem", "Rotatiecapaciteit van een geboute hoekverbinding (IDEA 11.2)", "De verbinding van 10.2 met bouten M27 10.9. Volgens EN 1993-1-8 6.4.2(2) heeft de verbinding voldoende rotatiecapaciteit als het kolompaneel op afschuiving maatgevend is en de bouten niet eerst bezwijken. IDEA StatiCa: 110 kNm bij 5 % rek, 120 kNm en 205 mrad bij 15 %, de bovenste boutrij 316 kN tegen F<sub>t,Rd</sub> = 330,5 kN. De berekening loopt tot 15 % rek in de platen; de bouten stoppen bij 100 %. Dit model haalt bij 15 % rek ongeveer 101 kNm en 69 mrad met de bouten op 61 %: de bouten bezwijken niet eerst en de rotatie is ruim boven de 15 mrad van EN 1993-1-8 6.4.3, dus de conclusie van het boek klopt. Het moment ligt 16 % onder dat van IDEA StatiCa en de rotatie bij 15 % rek is een derde ervan; rotaties bij zulke rekken hangen sterk af van het net en zijn geen strikte validatie.")),
    ("bolt_in_tapped_hole", ("bolts", "Bout M24 10.9 in een tapgat in een plaat van 40 mm, tot bezwijken", "Een bout M24 klasse 10.9 in een tapgat in S355 van 40 mm dik, met de metrische draad M24 x 3 in de passing 6g/6H van ISO 965-2 bij de grootste speling die de toleranties toelaten. De spoed is weggelaten (rotatiesymmetrische draad), het model is een sector van 5°. De bout wordt met verplaatsingssturing uit de plaat getrokken; de plaat steunt op een ring op de bovenkant. Bezwijken is plastische instorting met de treksterkte als vloeigrens (elastisch, bijna ideaal plastisch op R<sub>m</sub>, versteviging E/1000): de grootste kracht is vergeleken met A<sub>s</sub>·R<sub>m</sub> van ISO 898-1 en met de afschuifkracht van de draad in de plaat (Alexander 1977, VDI 2230). Insnoering en breuk zelf zitten niet in het model; de vergelijking met A<sub>s</sub>·R<sub>m</sub> is daarom geen strikte validatie.")),
    ("truss_bridge_project", ("projects", "Vakwerkbrug van 60 m met twee knopen als plaatmodel", "Een N-vakwerk van tien velden van 6 m, 7 m hoog, twee hoofdliggers op 8 m, met dwarsdragers, langsliggers en windverband, als staafmodel. De staven van de hoofdliggers zijn doorsneden van twee platen. Belastingen: eigen gewicht, 3 kN/m² op het dek, een puntlast van 100 kN op een dwarsdrager, en belastingmodel 1 op een rijbaan van 7 m. Twee knopen (K1 in de onderrand bij de eerste diagonaal, K2 in de onderrand midden in de overspanning) zijn als submodel van tri6-membranen uitgewerkt: de knoopplaat en de aansluitende staven tot anderhalve staafhoogte buiten de knoopplaat. Op de snede aan de linker rand krijgt het submodel de verplaatsingen van het staafmodel, op de andere sneden de snedekrachten, en de dwarsdrager en het windverband zitten erin als belasting op de knoop. Een submodel dat op alle sneden verplaatsingen krijgt, trekt hier 1,3 tot 2,2 keer de staafkrachten naar zich toe, omdat de knoopplaat stijver is dan de staven. Voor verkeer wordt het submodel aangedreven door de maatgevende verkeersstand van de diagonaal (K1) of de onderrand (K2). Gecontroleerd: de som van de reacties, de dwarskracht in een veld onder de puntlast (statisch bepaald), het deel daarvan in de diagonaal (vergelijking), de verkeerskracht in de eerste diagonaal tegen een handberekening met de invloedslijn (vergelijking: de handberekening verdeelt dwars met de hefboomregel, het model met de dwarsdragers), en in elk submodel de normaalkracht in de staafstroken op afstand van de knoopplaat tegen de staafkracht van het globale model.")),
])

CHAPTERS = OrderedDict([
    ("solids", ("Volume-elementen", "Elementen tet4, tet10, hex8 (met incompatibele modes), hex20, wedge6, wedge15 en pyramid5.")),
    ("contact", ("Contact", "Contact is in OSMF een veer met gedrag <i>compression_only</i> of <i>gap</i> tussen twee knopen of naar de vaste wereld. De rekenkern itereert tot elke veer op zijn eigen kracht-vervormingslijn ligt.")),
    ("surface", ("Vlakcontact met wrijving tussen schalen en volume-elementen", "Een contact is een paar vlakken: de knopen van het ene vlak (slave) tegen de elementvlakken van het andere (master). Een vlak is de vrije buitenkant van een groep volume-elementen, of de boven- of onderzijde van een groep schalen (het middenvlak plus een halve dikte). De netten hoeven niet op elkaar te passen. Elke knoop wordt één keer, op de onvervormde geometrie, op het vlak eronder geprojecteerd en gedraagt zich daarna als een contactveer naar dat punt: geen kracht zolang de spleet open is, een stijfheid per oppervlak als hij dicht is, en Coulomb-wrijving langs het vlak. De koppeling schuift niet mee met de slip: het is contact voor kleine verschuivingen. Een contact staat in het constructiemodel, tussen Shells en Solids (verzameling <i>contacts</i>, besluit K17, sinds 17 december 2026 in het formaat: specification/contact.md). Een contactvlak kan beperkt worden tot één of meer vlakken van een Solid (<i>faces</i>) of tot een gebied binnen een omtrek van knopen (<i>region</i>). De rekenkern vindt de elementen via hun <i>source</i>. Voor een net zonder constructiemodel staat het contact als <i>analysis_contacts</i> in het Analysis Model, met de elementen zelf. De uitkomst per knoop staat in <i>contact_force</i> (normaalkracht, wrijving, druk, opening).")),
    ("shells", ("Schaalelementen", "Elementen tri3, tri6, quad4, quad8 en quad9: vlakke schalen met MITC-dwarskracht en een boorstijfheid. Daarnaast de gekromde elementen MITC4 (vier knopen, Dvorkin & Bathe) en MITC9 (negen knopen, Bucalem & Bathe), te kiezen per schaaleigenschap, voor getordeerde vierhoeken en dubbelgekromde schalen. Voor wanden van volume-elementen is er het solid-shell-element: een hex8 met één element door de dikte, dat bij dunne wanden niet blokkeert. MITC4 heeft, net als het vlakke quad4, vier incompatibele membraanmodi, zodat buiging in het vlak niet blokkeert. Elke schaalbenchmark wordt ook met MITC4 en MITC9 gerekend; alleen bij plasticiteit (NAFEMS NL7, plastische schaal) niet, want daar gebruikt osmf-solve het vlakke element.")),
    ("nonlinear", ("Geometrisch niet-lineair", "Grote verplaatsingen en rotaties met kleine rekken. Staven en schalen rekenen corotationeel met hun lineaire elementstijfheid; volume-elementen met de totale Lagrange-formulering (Green-Lagrange rek). Lastcontrole, verplaatsingscontrole en booglengtemethode.")),
    ("plastic", ("Fysisch niet-lineair", "Von Mises-plasticiteit met isotrope versteviging voor volume-elementen (met consistente raakstijfheid) voor schalen (in lagen door de dikte) en voor staven (in vezels over de doorsnede).")),
    ("cables", ("Kabels", "Een kabel is in een niet-lineaire berekening een exacte elastische kettinglijn met een onbelaste lengte: één element, alleen trek, met doorhang onder eigen gewicht. In een lineaire berekening is het een rechte staaf met de Ernst-modulus bij de kabelkracht van de referentietoestand. Zo staat het in de OSMF-specificatie [B28, B29].")),
    ("concrete", ("Beton: voorspanning, kruip en krimp", "De kracht langs een voorspankabel met wrijving en ankerslip, de krachten van de kabel op de constructie, en de kruip- en krimpfuncties van EN 1992-1-1:2004. Dit zijn functies; de gefaseerde berekening in het volgende hoofdstuk gebruikt de kruip- en krimpfuncties.")),
    ("staged", ("Gefaseerd rekenen, kruip en krimp", "Een gefaseerde berekening telt lineaire fasen op. Een element dat erbij komt is spanningsloos in de vervormde constructie; een element of steunpunt dat weggaat geeft zijn krachten terug aan de constructie. Met <i>time_dependent</i> verstrijkt tussen twee fasen de tijd: staven van beton kruipen en krimpen volgens EN 1992-1-1 bijlage B, gerekend met de stap-voor-stap-methode met de trapeziumregel (Bažant 1972), standaard 24 tijdstappen per interval. Schalen en volume-elementen kruipen nog niet, en relaxatie van voorspanstaal zit er niet in.")),
    ("traffic", ("Invloedslijnen, verkeersbelasting en combinaties", "De Analysis Types <i>influence</i> en <i>traffic</i> van de specificatie (traffic.md). Een eenheidslast is een vrije puntlast op een Load Plane; verkeer wordt per uitkomst zo ongunstig mogelijk geplaatst met de invloedsvlakken: de ligging en nummering van de rijstroken, de plaats van elk voertuig langs zijn strook en de gelijkmatige last alleen waar die ongunstig werkt. Voertuigen en belastingmodellen zijn gegevens in het model; de waarden van een norm zitten niet in de rekenkern.")),
    ("submodel", ("Submodellering", "Een fijn lokaal model wordt op zijn sneden aangedreven door de verplaatsingen van een grof globaal model uit hetzelfde pakket. De verplaatsing op de plaats van een snedeknoop komt uit het globale element daar: een volume-element (vormfuncties), een schaal (vormfuncties, met de rotatie voor knopen boven of onder het middenvlak) of een staaf (kubische lijn door de einden, vlakke doorsnede). De lokale berekening is lineair statisch. Belastingen op het uitgesneden deel moeten in het lokale model opnieuw worden opgegeven. Een snede kan ook de snedekrachten van de globale staaf krijgen in plaats van de verplaatsingen (<i>force_nodes</i>), en de krachten van staven die in het uitgesneden deel eindigen kunnen er als belasting op (<i>loads</i>): zie het project met de vakwerkbrug. In alle drie de controles is de spanning in het midden van het submodel vergeleken met de liggertheorie; een controle met een spanningsconcentratie (waarvoor submodellering bedoeld is) ontbreekt nog.")),
    ("rivets", ("Geklonken verbindingen", "De modellen uit Rodenburg, Hengeveld en Maljaars (IABSE 2025) voor de omtrekspanning bij het klinknagelgat van stuiken met dubbele strips: de krachtsverdeling over de rijen, de spanningsconcentratie bij een gat en bij een gat dat door een pen wordt belast, en het plaatmodel met klinknagels als veren. Het volumemodel met wrijving en geklemde klinknagels is gemaakt voor één kolom van de lijven van detail 1 en 2; contact is daarbij knoop-op-knoop, dus voor kleine verschuivingen. De flenzen (verspringende klinknagels, meerdere kolommen) zijn gerekend als pennen in de eerste rij en als platen met veren; hele flenzen als volumemodel met klemming en wrijving zijn voor deze rekenkern te zwaar.")),
    ("bearings", ("Opleggingen", "Een lijntaats, een roloplegging met twee afgeplatte rollen en een punttaats, als volume-elementen met vlakcontact en wrijving. De contactdruk is vergeleken met Hertz, de spanning onder het oppervlak met McEwen, en het rollen met de starre kinematica (grote verplaatsingen, verschuivend contact). De belasting volgt een geschiedenis: eerst verticaal, dan horizontaal (niet-lineaire taak met <i>sequence</i>).")),
    ("bolts", ("Boutverbindingen", "Een bout in een tapgat met de draad als contact tussen volume-elementen, plasticiteit en een belasting tot bezwijken.")),
    ("fracture", ("Grote rekken en taaie breuk", "Plasticiteit van volume-elementen bij grote rekken met een ware spanning-rekkromme, en de schadeindex van een breukcriterium (Rice-Tracey of Bao-Wierzbicki). Eerst exact op een staaf, dan de trekproeven op bouten M16 8.8 met moer van Grimsmo e.a. zoals Yang, Veljkovic en Liu (2021) ze narekenen.")),
    ("projects", ("Projecten", "Grotere voorbeelden waarin meerdere onderdelen van de rekenkern samenwerken. De controles zijn deels strikt (evenwicht, statisch bepaalde krachten) en deels vergelijkingen met een handberekening; dat staat er per controle bij.")),
    ("cbfem", ("Staalverbindingen met de componentenmethode in eindige elementen (CBFEM)", "De voorbeelden uit het verificatieboek van IDEA StatiCa (Wald e.a., <i>Benchmark cases for advanced design of structural steel connections</i>, 2020), nagerekend met de rekenkern. Platen zijn quad4-schalen met von Mises-plasticiteit in negen lagen (S235 of S355, vloeiplateau met helling E/10000). Een las is een veer per knoop met de richtingsmethode van EN 1993-1-8 4.5.3.2 als vloeivoorwaarde op de keelspanning, elastisch-plastisch met herverdeling. Een bout is een veer met de trekwet van ISO 898-1 (alleen trek), een bilineaire afschuiving en een benutting volgens tabel 3.4 van EN 1993-1-8 (trek, afschuiving met trek, stuik, doorponsen); een voorgespannen bout glijdt bij zijn glijweerstand. De belasting stijgt tot het eerste onderdeel zijn grens bereikt: 5 % plastische rek in een plaat (EN 1993-1-5 bijlage C), 5 % plastische rek in een las, of 100 % benutting van een bout. Die belasting is de ontwerpweerstand. De referentie is de componentenmethode van EN 1993-1-8 met de waarden uit het boek (onafhankelijk); de CBFEM-uitkomst van IDEA StatiCa staat erbij als vergelijking met een ander programma en is geen validatie. Niet nagerekend zijn 5.9 (trapeziumvormige knoopplaat: het net van de rekenkern volgt geen schuine randen), 7.1 en 7.3 (ronde buizen: daarvoor is een cilindernet nodig dat de hulpfuncties nog niet maken), 7.2.4 (K-verbindingen met overlap), 8.4 (kokerkolom op een voetplaat: de componentenmethode in het boek is daar niet eenduidig) en hoofdstuk 12 (cyclische proeven van EQUALJOINTS: de rekenkern heeft geen cyclische versteviging).")),
    ("dynamics", ("Dynamica", "Eigenfrequenties met consistente massamatrix, responsspectrum volgens de OSMF-specificatie, tijdsintegratie (Newmark) en harmonische respons. De laatste twee zitten nog niet in het formaat en zijn alleen via Python aan te roepen.")),
])


def P(text, style=body):
    return Paragraph(text, style)


def fmt(v):
    a = abs(v)
    if v == 0:
        return "0"
    if a >= 1e5 or a < 1e-3:
        return f"{v:.4e}".replace("e+0", "e").replace("e-0", "e-").replace("e+", "e")
    return f"{v:.5g}"


def pct(e):
    a = abs(e) * 100
    if a < 5e-7:
        return "0"
    if a < 0.001:
        return f"{e * 100:+.1e} %"
    return f"{e * 100:+.3f} %".replace(".", ",")


def table(data, widths, align_right=(), header=True):
    t = Table(data, colWidths=widths, repeatRows=1 if header else 0)
    st = [("FONT", (0, 0), (-1, -1), FONT, 7.5), ("LEADING", (0, 0), (-1, -1), 9.5), ("TEXTCOLOR", (0, 0), (-1, -1), INK),
          ("LINEBELOW", (0, 0), (-1, -1), 0.25, GRID), ("VALIGN", (0, 0), (-1, -1), "TOP"),
          ("TOPPADDING", (0, 0), (-1, -1), 2), ("BOTTOMPADDING", (0, 0), (-1, -1), 2),
          ("LEFTPADDING", (0, 0), (-1, -1), 3), ("RIGHTPADDING", (0, 0), (-1, -1), 3)]
    if header:
        st += [("FONT", (0, 0), (-1, 0), BOLD, 7.5), ("BACKGROUND", (0, 0), (-1, 0), HEAD), ("LINEBELOW", (0, 0), (-1, 0), 0.6, INK)]
    for c in align_right:
        st.append(("ALIGN", (c, 0), (c, -1), "RIGHT"))
    t.setStyle(TableStyle(st))
    return t


def bench_table(rows):
    data = [["Model", "Grootheid", "Berekend", "Referentie", "Afwijking", "Tolerantie"]]
    last = None
    for r in rows:
        if r["tol"] == 0 or r["quantity"].startswith("completion"):
            val, ref, dev, tol = ("ja" if r["ok"] else "nee"), "ja", "", ""
        else:
            val, ref, dev = fmt(r["value"]) + (" " + r["unit"] if r["unit"] not in ("", "-") else ""), fmt(r["target"]), pct(r["error"])
            tol = f"{r['tol'] * 100:g} %".replace(".", ",")
        name = r["benchmark"] if r["benchmark"] != last else ""
        last = r["benchmark"]
        devp = Paragraph(dev if r["ok"] else f'<font color="#b42318"><b>{dev}</b></font>', ParagraphStyle("r", parent=small, alignment=2))
        data.append([P(name, small), P(r["quantity"], small), val, ref, devp, tol])
    return table(data, [40 * mm, 47 * mm, 27 * mm, 23 * mm, 20 * mm, 17 * mm], align_right=(2, 3, 4, 5))


def chart(c, width=170 * mm, height=62 * mm):
    d = Drawing(width, height + 14)
    lp = LinePlot()
    lp.x, lp.y, lp.width, lp.height = 36, 26, width - 150, height - 30
    lp.data = [list(zip(s["x"], s["y"])) for s in c["series"]]
    cols = [ACC, colors.HexColor("#c2571a"), colors.HexColor("#6b7785")]
    for i, s in enumerate(c["series"]):
        col = cols[i % 3]
        lp.lines[i].strokeColor = col
        lp.lines[i].strokeWidth = 0.9 if s.get("line", True) else 0
        if not s.get("line", True):
            lp.lines[i].strokeColor = None
        if s.get("points"):
            lp.lines[i].symbol = makeMarker("FilledCircle" if not s.get("line", True) else "Circle", size=3.2 if not s.get("line", True) else 2.2)
            lp.lines[i].symbol.fillColor = col
            lp.lines[i].symbol.strokeColor = col
        y0 = height - 6 - 11 * i
        x0 = width - 104
        d.add(Line(x0, y0 + 3, x0 + 14, y0 + 3, strokeColor=col, strokeWidth=1.2))
        d.add(String(x0 + 18, y0, s["name"], fontName=FONT, fontSize=7, fillColor=INK))
    for ax in (lp.xValueAxis, lp.yValueAxis):
        ax.labels.fontName, ax.labels.fontSize = FONT, 6.5
        ax.strokeColor = INK
        ax.strokeWidth = 0.4
        ax.visibleGrid = True
        ax.gridStrokeColor = GRID
        ax.gridStrokeWidth = 0.25
    d.add(lp)
    d.add(String(36, height + 4, c["title"], fontName=BOLD, fontSize=8, fillColor=INK))
    d.add(String(36 + lp.width / 2, 4, c["xlabel"], fontName=FONT, fontSize=7, fillColor=INK, textAnchor="middle"))
    d.add(String(4, height - 2, c["ylabel"], fontName=FONT, fontSize=7, fillColor=INK))
    return d


def build(bench, out, gsa=None, bridge=None, extra=None):
    story = []
    n = len(bench)
    bad = [r for r in bench if not r["ok"]]
    today = datetime.date.today().strftime("%d-%m-%Y")
    story += [Spacer(1, 30 * mm), P("Validatierapport", title), P("Rekenkern <b>osmf-solve</b> voor het Open Structural Model Format", sub),
              Spacer(1, 4 * mm), P(f"Dit rapport wordt gemaakt uit de uitkomsten van de benchmarks zelf (<font face='{FONT}'>python -m benchmarks.report</font>) en is dus opnieuw te maken na elke wijziging.", body),
              Spacer(1, 6 * mm), P("Samenvatting", h1)]
    parts = OrderedDict()
    for r in bench:
        ch = TEXT.get(r["function"], ("other",))[0]
        parts.setdefault(ch, []).append(r)
    summ = [["Onderdeel", "Controles", "Buiten tolerantie", "Grootste afwijking van een referentie"]]
    if gsa:
        good = [g for g in gsa if g["worst"] < 1e-3]
        summ.append(["Staafwerken tegen Oasys GSA (30 modellen)", str(sum(g["n"] for g in gsa)), "zie hoofdstuk 2", f"{max(g['worst'] for g in good):.1e} (27 modellen)".replace(".", ",")])
    if bridge:
        summ.append(["Boogbrug tegen Oasys GSA (12 belastinggevallen)", "", "", "0,2 % op verplaatsingen en reacties"])
    for ch, rows in parts.items():
        real = [r for r in rows if r["tol"] > 1e-6 and r["target"] != 1.0 or r["tol"] >= 0.001]
        worst = max((abs(r["error"]) for r in rows if r["tol"] > 0), default=0.0)
        summ.append([CHAPTERS.get(ch, (ch,))[0], str(len(rows)), str(sum(not r["ok"] for r in rows)), pct(worst).replace("+", "")])
    story.append(table(summ, [70 * mm, 20 * mm, 30 * mm, 56 * mm], align_right=(1, 2)))
    story.append(Spacer(1, 3 * mm))
    story.append(P(f"In totaal {n} controles uit benchmarks, waarvan {len(bad)} buiten de vooraf gekozen tolerantie. "
                   "Elke controle vergelijkt een berekende waarde met een referentie die niet uit deze rekenkern komt: een exacte oplossing, "
                   "een gepubliceerde benchmark (NAFEMS, Sze e.a., MacNeal & Harder), of de uitkomst van een ander programma (Oasys GSA, Altair OptiStruct). "
                   "De tolerantie hoort bij het gebruikte net: een grof net van eenvoudige elementen krijgt meer ruimte dan een fijn net, en dat staat er steeds bij.", body))
    story.append(P("Wat dit rapport niet aantoont", h2))
    for t in (extra or {}).get("limits", LIMITS):
        story.append(Paragraph(t, bullet, bulletText="•"))
    story.append(P("1. Werkwijze", h1))
    story.append(P("De rekenkern leest een OSMF-pakket (.smf), rekent de taken uit het pakket door en schrijft de resultaten als .smr (HDF5), zoals de specificatie voorschrijft. "
                   "Elke benchmark bouwt zijn model als OSMF-pakket, laat het door dezelfde weg rekenen als een gewoon model en leest de uitkomsten uit het resultaat. "
                   "Er is dus geen aparte testingang: wat hier gevalideerd wordt, is de keten die ook voor echte modellen loopt.", body))
    story.append(P("Opnieuw draaien: <font face='{0}'>python -m benchmarks.run --json bench.json</font> en daarna <font face='{0}'>python -m benchmarks.report bench.json rapport.pdf</font>, in de map tools/python van de repository (branch claude/solver). "
                   "De namen van modellen en grootheden in de tabellen zijn Engels, zoals in de code en de specificatie.".format(FONT), body))
    num = 1
    if gsa:
        num += 1
        story.append(PageBreak())
        story.append(P(f"{num}. Staafwerken tegen Oasys GSA", h1))
        story.append(P("De dertig 2D-modellen uit de GSA-proefimport zijn opnieuw doorgerekend en vergeleken met de resultaten die GSA zelf gaf en die als .smr bij de modellen staan. "
                       "De maat is het grootste verschil gedeeld door de grootste referentiewaarde van die grootheid, over alle knopen, staven en posities.", body))
        data = [["Model", "Omschrijving", "Analyses", "Vergelijkingen", "Grootste verschil"]]
        kn = {"linear_static": "lineair", "linear_buckling": "knik", "nonlinear_static+geo": "2e orde", "nonlinear_static": "niet-lineair", "modal": "modaal"}
        for g in gsa:
            w = f"{g['worst']:.1e}".replace(".", ",")
            if g["worst"] > 1e-3:
                w = f'<font color="#b42318"><b>{w}</b></font>'
            data.append([g["model"], P(g["name"].split(" ", 1)[-1] if g["name"].startswith("V") else g["name"], small),
                         P(", ".join(kn.get(k, k) for k in g["kinds"]), small), str(g["n"]), Paragraph(w, ParagraphStyle("r", parent=small, alignment=2))])
        story.append(table(data, [28 * mm, 62 * mm, 34 * mm, 24 * mm, 26 * mm], align_right=(3, 4)))
        story.append(Spacer(1, 2 * mm))
        for t in GSA_NOTES:
            story.append(Paragraph(t, bullet, bulletText="•"))
    if bridge:
        num += 1
        story.append(P(f"{num}. Boogbrug tegen Oasys GSA", h1))
        story.append(P("Het brugmodel uit de GSA-boogbrugimport: 4737 knopen, 6957 staafelementen, 4300 schaalelementen (quad4), starre koppelingen, twee grondveren, twee bouwfasen en twaalf belastinggevallen. "
                       "De rekenkern lost het in ongeveer 75 seconden op. Per grootheid staat hieronder het grootste verschil over alle belastinggevallen, gedeeld door de grootste referentiewaarde van die grootheid, "
                       "en het verschil dat 99 % van de waarden niet overschrijdt (95 % voor de schaalkrachten).", body))
        keys = OrderedDict()
        for row in bridge:
            for k, (a, b) in row["q"].items():
                m = keys.setdefault(k, [0.0, 0.0])
                m[0], m[1] = max(m[0], a), max(m[1], b)
        lab = {"transl": "Verplaatsingen ux, uy, uz", "rx": "Rotatie rx", "ry": "Rotatie ry", "rz": "Rotatie rz", "n": "Staaf: normaalkracht n",
               "vy": "Staaf: dwarskracht vy", "vz": "Staaf: dwarskracht vz", "mt": "Staaf: wringend moment mt", "my": "Staaf: moment my", "mz": "Staaf: moment mz"}
        data = [["Grootheid", "Grootste verschil", "99 % (schalen 95 %) binnen"]]
        data.append(["Oplegreacties", "0,24 %", ""])
        for k, (a, b) in keys.items():
            data.append([lab.get(k, k.replace("shell ", "Schaal: ")), f"{a * 100:.1f} %".replace(".", ","), f"{b * 100:.2f} %".replace(".", ",")])
        story.append(table(data, [70 * mm, 40 * mm, 50 * mm], align_right=(1, 2)))
        story.append(Spacer(1, 2 * mm))
        for t in BRIDGE_NOTES:
            story.append(Paragraph(t, bullet, bulletText="•"))
    for ch, rows in parts.items():
        num += 1
        story.append(PageBreak())
        ttl, intro = CHAPTERS.get(ch, (ch, ""))
        story.append(P(f"{num}. {ttl}", h1))
        story.append(P(intro, body))
        byf = OrderedDict()
        for r in rows:
            byf.setdefault(r["function"], []).append(r)
        for fn, rr in byf.items():
            _, head, desc = TEXT.get(fn, ("", fn, ""))
            block = [P(head, h2), P(desc, body), bench_table(rr)]
            srcs = sorted({r["source"] for r in rr if r["source"]})
            notes = sorted({r["note"] for r in rr if r.get("note")})
            if srcs:
                block.append(P("Referentie: " + "; ".join(srcs), small))
            if notes:
                block.append(P("Opmerking: " + "; ".join(notes), small))
            story.append(KeepTogether(block[:2]) if len(rr) > 14 else KeepTogether(block))
            if len(rr) > 14:
                story += block[2:]
            for r in rr:
                if r.get("curve"):
                    story.append(Spacer(1, 2 * mm))
                    story.append(chart(r["curve"]))
            story.append(Spacer(1, 2 * mm))
    num += 1
    story.append(PageBreak())
    story.append(P(f"{num}. Bronnen", h1))
    for t in SOURCES:
        story.append(Paragraph(t, bullet, bulletText="•"))

    def footer(canvas, doc):
        canvas.saveState()
        canvas.setFont(FONT, 7)
        canvas.setFillColor(colors.HexColor("#6b7785"))
        canvas.drawString(18 * mm, 10 * mm, "Validatierapport osmf-solve")
        canvas.drawRightString(A4[0] - 18 * mm, 10 * mm, str(doc.page))
        canvas.restoreState()
    SimpleDocTemplate(out, pagesize=A4, leftMargin=18 * mm, rightMargin=18 * mm, topMargin=16 * mm, bottomMargin=18 * mm,
                      title="Validatierapport osmf-solve", author="osmf-solve").build(story, onFirstPage=footer, onLaterPages=footer)


LIMITS = [
    "Beton: in staven rekent de vezeldoorsnede met beton zonder trek en vloeiend staal, maar zonder geheugen (ontlasten volgt de belastingskromme), zonder tension stiffening, zonder grensrek en zonder dwarskrachtbezwijken. Platen en volume-elementen hebben alleen Von Mises-plasticiteit; gewapend beton in platen bestaat nog niet. Kruip en krimp werken alleen op staven.",
    "Contact: knoop-op-knoop met veren, of vlakcontact (knoop-op-vlak) tussen schalen en volume-elementen met niet passende netten, beide met Coulomb-wrijving. Het vlakcontact koppelt standaard elke knoop één keer aan een punt van het andere vlak (kleine verschuivingen); met <i>finite</i> schuift de koppeling mee. De druk per knoop is bij niet passende netten onrustig (tot ruim 10 %), de resultanten kloppen. Een tweezijdige (mortar) formulering is er niet. Vlakcontact zit in het formaat (K17), en sinds K18 ook contact van staven en plaatranden, zelfcontact en grote verschuivingen; wrijving in een losse veer nog niet (voorstel K16). Bij grote verschuivingen wordt de koppeling per iteratie opnieuw gemaakt; de eigen geometrische stijfheid van het contact ontbreekt, grote rotaties van het slave-vlak zijn niet getoetst, en met wrijving is de convergentie traag. Lijn op lijn (staven, randen) rekent met kleine verschuivingen en rechte randen. Zelfcontact dat pas na vervorming ontstaat is gebouwd maar nog niet met een benchmark getoetst. Een contactvlak op een deel van een onderdeel volgt de elementranden: het net moet de omtrek van het gebied volgen.",
    "Bij grote verplaatsingen houden koppelingen hun vorm voor kleine rotaties, belastingen houden hun richting (geen volgende belasting) en werken druk- en trekstaven in beide richtingen.",
    "Verkeer: de invloedslijn is lineair tussen de lastpunten, volume-elementen worden niet belast, en Lists worden niet gelezen. Vrije temperatuurlasten, Scaled Modes in combinaties en toetsingen rekent de rekenkern niet.",
    "Tijdsintegratie en harmonische respons zitten niet in het formaat en zijn alleen als Python-functie aan te roepen.",
    "Enkele referenties zijn een eigen, onafhankelijk uitgewerkte oplossing in plaats van een gepubliceerde waarde; dat staat er dan bij. Een echte Tekla-export en een model met gewapend beton uit de praktijk zijn nog niet gerekend.",
    "De vergelijking met GSA zegt dat twee programma's hetzelfde rekenen, niet dat het model de werkelijkheid goed beschrijft.",
]
GSA_NOTES = [
    "27 van de 30 modellen komen overeen tot op 4·10⁻⁵ of beter: lineair, knik (kniklasten en knikvormen) en tweede orde met scheefstand, staafkromming en knikvorm als imperfectie.",
    "V13 en V14 (vakwerken): het verschil van 10⁻³ zit in staven en reacties die nul horen te zijn. De GSA-referentie bevat daar afrondingsruis; de krachten in de dragende staven kloppen.",
    "V26: het verschil komt uit de testdata, niet uit de berekening. GSA behandelt een bijna verticale staaf als verticaal en legt de lokale y-as dan langs de globale Y; de importer schreef de as met het omgekeerde teken weg. Met de as hersteld (laatste regel) is het verschil 3·10⁻⁵.",
]
BRIDGE_NOTES = [
    "Verplaatsingen, reacties en normaalkrachten komen overeen binnen 0,1 tot 0,5 %. De overige staafkrachten liggen voor 99 % van de waarden binnen ongeveer 3 %, met plaatselijk grotere verschillen.",
    "De rotatie rz van knopen in de schalen is de boorrotatie. Die hangt af van de gekozen schaalformulering en is tussen programma's niet vergelijkbaar; het grote verschil daar is verwacht.",
    "De schaalkrachten verschillen plaatselijk meer omdat beide programma's de waarden op een eigen manier van de integratiepunten naar de knopen brengen. De verschillen zijn nog niet verder uitgezocht.",
    "Torsiestijfheid van de hoofdligger: de hoofdligger is een open pi-profiel en GSA rekent hem zo, Σ b·t³/3. Over de lengte (doorsneden Copy 2, 3 en 4) geeft de eigen torsieberekening van de rekenkern hetzelfde binnen 10 %. Alleen de doorsnede van de eindstukken (Section 1, 30 elementen bij x = ±99 tot ±104 m) vormt zoals hij getekend is een gesloten cel: twee lijven, een doorgaande onderplaat en een plaat tussen de lijven. De rekenkern vindt daar 5,3·10⁻² m⁴, GSA 8,0·10⁻⁵ m⁴. Voor deze vergelijking is de GSA-waarde overgenomen. Of de eindstukken echt gesloten zijn, is een vraag aan de constructeur; een eerdere versie van dit rapport noemde ten onrechte de hele hoofdligger een koker.",
]
SOURCES = [
    "NAFEMS (1990). The Standard NAFEMS Benchmarks, TNSB Rev. 3. Test LE10.",
    "Rodenburg, J.D., Hengeveld, S., Maljaars, J. (2025). Fatigue resistance of hot-riveted double covered joints with complex lay-out. IABSE Congress Ghent 2025, 1741-1749.",
    "Maljaars, J., Hengeveld, S.T., Rodenburg, J. (2024). Fatigue driving force of riveted shear joints in bridges: replacing the net section stress. Int. J. Fatigue 187, 108466.",
    "NAFEMS (1987). Selected Benchmarks for Natural Frequency Analysis. Tests FV32 en FV52.",
    "NAFEMS (1989). Selected Benchmarks for Forced Vibration. Test 5.",
    "Konter, A. (2006). Advanced Finite Element Contact Benchmarks. NAFEMS. Benchmark 1.",
    "Sze, K.Y., Liu, X.H., Lo, S.H. (2004). Popular benchmark problems for geometric nonlinear analysis of shells. Finite Elements in Analysis and Design 40, 1551-1569.",
    "Mattiasson, K. (1981). Numerical results from large deflection beam and frame problems analysed by means of elliptic integrals. Int. J. Numer. Methods Eng. 17, 145-153.",
    "MacNeal, R.H., Harder, R.L. (1985). A proposed standard set of problems to test finite element accuracy. Finite Elements in Analysis and Design 1, 3-20.",
    "Timoshenko, S., Woinowsky-Krieger, S. (1959). Theory of Plates and Shells. McGraw-Hill.",
    "Hill, R. (1950). The Mathematical Theory of Plasticity. Oxford.",
    "de Souza Neto, E.A., Perić, D., Owen, D.R.J. (2008). Computational Methods for Plasticity. Wiley.",
    "Altair OptiStruct Verification Problems, OS-V: 0455 Simply-Supported Solid Square Plate (help.altair.com).",
    "EN 1992-1-1:2004. Eurocode 2: Ontwerp en berekening van betonconstructies, deel 1-1. Paragraaf 3.1.4, tabel 3.2 en bijlage B.",
    "Oasys GSA: referentieresultaten bij de dertig 2D-modellen en het boogbrugmodel uit de proefimports van dit project.",
]


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("bench")
    ap.add_argument("out")
    ap.add_argument("--gsa")
    ap.add_argument("--bridge")
    a = ap.parse_args(argv)
    ld = lambda p: json.load(open(p)) if p else None
    build(ld(a.bench), a.out, ld(a.gsa), ld(a.bridge))


if __name__ == "__main__":
    main()
