"""Example library: python -m benchmarks.examples <folder>

Writes one folder per example with the OSMF package(s) and a PDF (Dutch) that says what is in the example, how
the calculation works and what must come out. The examples are benchmarks of this package, so every expected
value in a PDF is checked each time the library is built.
"""
from __future__ import annotations

import datetime
import shutil
import sys
import time
from pathlib import Path

import numpy as np
from reportlab.graphics.shapes import Circle, Drawing, Line
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.platypus import Image, KeepTogether, Paragraph, SimpleDocTemplate, Spacer

from osmf_solver.package import read_package

from . import bearings, bolts, idea_bases, idea_bolts, idea_buckling, idea_frames, idea_hollow, idea_welds, cables, fracture, concrete, contact, dynamics, nonlinear, rivets, shells, surface, solids, staged, submodel, traffic, truss_bridge
from .common import WRITTEN
from .report import ACC, FONT, GRID, INK, P, TEXT, bench_table, body, bullet, h1, h2, small, table, title

# (function, title, how it works, what to look at)
EXAMPLES = [
    (shells.simply_supported_plate, "Vrij opgelegde plaat onder gelijkmatige last",
     "Een lineair statische taak met één belastingsgeval. De plaat is met vijf elementtypen gemodelleerd, elk in een eigen pakket, zodat je de elementen kunt vergelijken. De randen zijn opgelegd in z; de rotatie langs de rand is vastgehouden (harde oplegging).",
     "De doorbuiging in het midden staat in node_displacement (uz); de momenten in shell_force (mx, my) op de knopen van de elementen."),
    (solids.nafems_le10, "Dikke elliptische plaat van volume-elementen (NAFEMS LE10)",
     "Een kwart van de plaat met symmetrievlakken als opleggingen en een druk op het bovenvlak (Solid Surface Load). Grove en fijne netten van hex20 en tet10, zoals NAFEMS voorschrijft.",
     "De spanning sy in punt D staat in solid_stress op de elementknopen; het gemiddelde over de elementen aan dat punt moet -5,38 MPa zijn."),
    (contact.hertz, "Cilinder op een blok: contact volgens Hertz",
     "Contact is een rij veren met gedrag compression_only tussen de knopen van cilinder en blok. De rekenkern herhaalt de lineaire berekening tot elke veer op zijn eigen lijn ligt: dicht en op druk, of open en krachtloos.",
     "De halve contactbreedte volgt uit welke veren dragen (spring_force), de contactdruk uit de veerkrachten gedeeld door hun oppervlak."),
    (nonlinear.elastica, "Uitkraging met grote verplaatsingen (elastica)",
     "Een taak nonlinear_static met geometric en lastcontrole in stappen. Staven en schalen rekenen corotationeel: het element draait mee en houdt zijn lineaire stijfheid.",
     "De verplaatsing van het uiteinde bij elke laststap, tegen de oplossing met elliptische integralen."),
    (nonlinear.plastic_frames, "Bezwijklast van liggers en een portaal",
     "Een taak nonlinear_static met material en verplaatsingscontrole (path_following). De doorsnede is in vezels verdeeld; bij het vloeimoment ontstaat een plastisch scharnier. Gebruik korte elementen bij de scharnieren.",
     "De lastfactor (attribuut load_factor van het geval) maal de opgegeven last is de bezwijklast; vergelijk met de plastische scharniertheorie."),
    (cables.stay_pretension, "Tuikabel met voorspanning",
     "Een kabel is een staaf met element_type cable en een onbelaste lengte of een voorspankracht. In een niet-lineaire berekening is het een exacte kettinglijn; in een lineaire een staaf met de Ernst-modulus.",
     "De kabelkracht in beam_force (n) en de doorhang en lengte in cable_geometry."),
    (staged.span_by_span, "Brug veld voor veld gebouwd",
     "Een gefaseerde taak met drie Structural States: eerste veld, tweede veld erbij, tussensteunpunt weg. Elke fase heeft zijn eigen belasting; het eigen gewicht van het tweede veld werkt alleen op wat in die fase bijkomt (self_weight_state).",
     "Per fase een geval met de opgetelde uitkomsten: momenten in beam_force, doorbuiging in node_displacement."),
    (staged.made_continuous, "Twee velden doorgaand gemaakt: herverdeling door kruip",
     "Een gefaseerde taak met time_dependent. Het materiaal heeft kruipgegevens (EN 1992-1-1 bijlage B). Tussen de fasen verstrijkt de tijd en kruipt het beton, waardoor het steunpuntsmoment groeit.",
     "Het steunpuntsmoment na 10 000 dagen, tegen de oplossing van de integraalvergelijking."),
    (staged.composite_girder, "Staal-betonligger in twee bouwfasen",
     "Eén doorsnede uit delen (geometry Section). De betonplaat heeft active_from en doet pas mee vanaf de tweede fase. Het beton telt mee naar verhouding van de elasticiteitsmoduli.",
     "De doorbuiging na elke fase, en in het tweede pakket de horizontale oplegreactie doordat de staafas door de onderflens loopt."),
    (concrete.rc_beam, "Ligger van gewapend beton tot bezwijken",
     "Een geometry Section met wapeningsstaven (bars). Met material = true krijgt het beton een wet zonder trek en vloeit het staal. Het materiaal kiest de betonwet met de uitbreiding concrete_law.",
     "Doorbuiging bij 50 % en 90 % van de last, de rekken in beam_fibre_strain en de last bij grote doorbuiging tegen de momentcapaciteit."),
    (concrete.prestressed_fibres, "Voorgespannen ligger met de kabel in de doorsnede",
     "De kabel is een staaf in de doorsnede met een voorrek (prestrain) op zijn materiaal. De voorspanning werkt via de vezels: de ligger buigt op zonder belasting en scheurt pas bij hogere last.",
     "De opbuiging onder alleen voorspanning, de doorbuiging bij drie lastniveaus en de bezwijklast."),
    (traffic.influence_lines, "Invloedslijnen van liggers",
     "Een taak influence met een Load Plane en lastpunten op een lijn. Een eenheidslast van 1 N staat om de beurt op elk lastpunt; het resultaat heeft een extra eerste as met de lastpunten.",
     "beam_force/values[lastpunt, element, positie, component] is de invloedswaarde; load_points geeft de plaats van elk lastpunt."),
    (traffic.traffic_lanes, "Verkeer op rijstroken (belastingmodel 1 en 2)",
     "Een Carriageway op de Load Plane, voertuigen (tandemstelsels) en een Traffic Load Model met de last per strooknummer. De taak traffic zoekt per uitkomst de ongunstigste strookindeling, nummering en voertuigpositie.",
     "values heeft per uitkomst een maximum en een minimum; governing wijst naar de rij van configurations met de maatgevende plaatsing."),
    (traffic.combinations, "Combinaties en omhullenden",
     "Combinations met een factorbereik en met of-of, verkeer als term, en een Envelope over gevallen en combinaties. De rekenkern schrijft ze na de taken weg in een eigen resultaatbestand.",
     "In …_combinations.smr staan onder envelopes/ de uitersten met de maatgevende factoren per uitkomst."),
    (traffic.free_loads, "Vrije lasten op een Load Plane",
     "Vrije punt-, lijn- en vlaklasten staan in globale coördinaten en worden bij het rekenen verdeeld over de liggers (hefboomregel) of de schalen onder het punt.",
     "De momenten in de liggers en de som van de oplegreacties; een deel van de last dat nergens op valt, wordt gemeld."),
    (submodel.beam_to_shell, "Submodel van schalen in een staafmodel",
     "Het pakket bevat twee Analysis Models: de uitkraging als staven, en het middenstuk als fijn schaalmodel. De taak van het schaalmodel noemt de snedeknopen en het aandrijvende geval (uitbreiding submodel).",
     "De spanning en doorbuiging in het midden van het submodel moeten die van de liggertheorie zijn."),
    (dynamics.beam_frequencies, "Eigenfrequenties van een ligger",
     "Een taak modal met het aantal gevraagde trillingsvormen. De massa komt uit de dichtheid van het materiaal (consistente massamatrix).",
     "Elke trillingsvorm is een deelresultaat met het attribuut frequency; node_displacement is de vorm."),
    (rivets.rivet_rows, "Geklonken stuik: krachtsverdeling over de rijen als veersysteem",
     "Ply, strips en klinknagels zijn veren (spring2) in een rij, één kolom klinknagels. De stijfheden komen uit de formules van Maljaars, Hengeveld en Rodenburg (2024); de geometrie is die van de lijven van detail 1 en 2 uit Rodenburg e.a. (IABSE 2025).",
     "De kracht in de veer van de eerste rij gedeeld door de last (spring_force) is de fractie f1 waarmee het analytische model de omtrekspanning bepaalt."),
    (rivets.hole_in_strip, "Strip met een gat: spanningsconcentratie",
     "Een halve strip van quad8-schalen als membraan, met een net dat naar het gat toe verfijnt. De trek staat als knooplasten op de twee einden.",
     "De grootste hoofdspanning aan de rand van het gat (shell_force gedeeld door de dikte), gedeeld door de spanning op de netto doorsnede."),
    (rivets.pin_loaded_hole, "Gat belast door een klinknagel: contact zonder wrijving",
     "Dezelfde strip, nu met een elastische pen in het gat. Pen en gat raken elkaar via veren met gedrag compression_only langs de straal; de pen is in zijn kern vastgehouden. De zijranden zijn symmetrievlakken: een rij klinknagels.",
     "Welke veren dragen (spring_force) geeft de contactboog; de grootste hoofdspanning aan de rand van het gat geeft K_t,pin. De volumemodellen van de paper liggen 5 tot 10 % hoger, omdat daar de klinknagel over de dikte buigt."),
    (rivets.riveted_web, "Lijfplaatstuik met klinknagels als veren (detail 1 uit de paper)",
     "De lijfplaat en de twee strips zijn membranen van quad8-schalen op hetzelfde net; tien veren in x en y verbinden ze op de plaats van de klinknagels. De strips lopen door over het symmetrievlak, de lijfplaat eindigt daar.",
     "De krachten per klinknagel (spring_force): de eerste rij draagt 58 % van de last, en binnen de rij verschillen de klinknagels enkele procenten."),
    (contact.friction_bar, "Wrijving: staaf op een vlak, trekken en loslaten",
     "Elke knoop van de staaf heeft een contactveer met de uitbreiding friction: x is de normaal, y en z glijden zodra hun kracht groter wordt dan mu maal de druk. De taak is nonlinear_static met de uitbreiding sequence: de drie gevallen (aandrukken, trekken, loslaten) zijn een lastgeschiedenis.",
     "De sliplengte volgt uit welke veren op hun grens zitten (spring_force); na het loslaten blijft de helft van de eindverplaatsing over."),
    (rivets.riveted_joint_solid, "Geklonken stuik als volumemodel: klemmen, belasten, ontlasten",
     "Een achtste model van één kolom klinknagels: plaat, strip en twee klinknagels van hex8-elementen. Alle raakvlakken zijn contactveren met wrijving. Geval 1 koelt de klinknagels af (klemkracht), geval 2 zet de trek erop, geval 3 haalt hem weer weg; de taak rekent ze als lastgeschiedenis. Rekentijd ongeveer drie minuten.",
     "De omtrekspanning is s1 in solid_stress aan de rand van het gat in de eerste rij; de variatie is het verschil tussen geval 2 en geval 3 in dezelfde knoop."),
    (surface.shell_on_solid, "Vlakcontact met wrijving: schaal op volume-elementen",
     "Het contact staat als analysis_contacts in het Analysis Model: de elementen van de schaal (slave) en van de voet (master), en de wrijvingscoëfficiënt. De netten passen niet op elkaar; elke schaalknoop zoekt zelf het vlak eronder. Twee pakketten: een duw waarbij de plaat kleeft en een waarbij hij glijdt.",
     "In contact_force staan per knoop de normaalkracht, de wrijving, de druk en de opening. De som van de wrijving is de duw zolang de plaat kleeft, en mu maal de normaalkracht als hij glijdt."),
    (surface.leaf_springs_members, "Contact in het constructiemodel: twee uitkragende platen met een spleet",
     "De twee platen zijn Shells in het constructiemodel, met een Contact ertussen (contacts in structural/model.json). De rekenelementen verwijzen met source naar hun Shell, zodat de rekenkern zelf de elementen van beide vlakken vindt. Netten van 10 en 7 elementen; de spleet van 4 mm volgt uit de geometrie en de diktes.",
     "De contactkracht op de eindlijn en de doorbuiging van beide platen, tegen de liggertheorie."),
    (surface.hertz_surface, "Vlakcontact: cilinder op blok met niet passende netten",
     "De proef van Hertz met 32 elementen op de cilinder en 21 op het blok. De tolerantie van het contact is zo gekozen dat alleen de knopen in de buurt van het raakpunt meedoen.",
     "De contactbreedte en de top van de drukverdeling volgens Hertz; de druk per knoop is onrustiger dan bij passende netten."),
    (surface.contact_region, "Contact op een deel van een vlak: plaat op een blok",
     "De plaat is een Shell en het blok een Solid in het constructiemodel. Het Contact noemt van de plaat een gebied (region: een gesloten keten van vier knopen, een strook van 0,3 m) en van het blok het bovenvlak (faces: [2]). Zo leg je een contact op een vlak van de geometrie vast. De belasting staat alleen op de strook.",
     "In contact_force staan alleen knopen binnen de strook, vijftien stuks; de som van de normaalkrachten is de belasting van 36 kN."),
    (surface.sliding_block, "Grote verschuiving: een blok over een strook geschoven",
     "Het blok ligt op een vrij opgelegde strook en wordt 0,45 m verschoven, negen elementlengtes. Het Analysis Contact heeft sliding: finite, zodat de koppeling tussen blokknopen en strookvlakken met het blok meegaat. De verschuiving is een opgelegde verplaatsing van de knopen midden boven op het blok.",
     "De resultante van contact_force ligt onder het midden van het verschoven blok (x = 0,75 m) en de doorbuiging van de strook volgt de liggertheorie voor de last op de nieuwe plaats."),
    (surface.self_contact, "Zelfcontact: een gevouwen strook die op zichzelf sluit",
     "Eén strook met twee benen en een lijf. Het contact noemt dezelfde elementen als slave en als master. Het bovenste been wordt belast en komt na 4 mm op het onderste te liggen.",
     "De contactkracht en de doorbuiging van beide benen volgens de liggertheorie."),
    (surface.beam_on_plate_members, "Contact van een staaf op een plaat",
     "Een Beam en een Shell in het constructiemodel met een Contact ertussen. Bij de Beam staan offset (de halve hoogte: de afstand van de as tot de onderkant) en width (de breedte van de contactstrook).",
     "De contactkracht aan het uiteinde en de doorbuiging van staaf en plaat volgens de liggertheorie."),
    (surface.crossing_beams, "Contact van twee kruisende staven",
     "Twee vrij opgelegde staven kruisen elkaar met 2 mm ruimte; de assen liggen een staafhoogte plus de ruimte uit elkaar en beide vlakken hebben offset een halve hoogte. De bovenste wordt in het midden belast.",
     "Eén contactpunt op de kruising; de contactkracht en de doorbuigingen volgens de liggertheorie."),
    (surface.edge_on_plate_members, "Contact van een plaatrand op een plaat",
     "Een strook op zijn kant boven een plaat. Het Contact noemt rand 1 van de Shell (edges) als slave en de plaat als master.",
     "De contactkracht en de doorbuigingen volgens de liggertheorie, met afschuifvervorming van de strook."),
    (traffic.traffic_state, "De maatgevende verkeersstand als belastingsgeval",
     "Na een taak traffic staat per uitkomst de maatgevende plaatsing vast. Een Analysis Case in een lineair statische taak met de uitbreiding osmf_solver.traffic_state (geval, grootheid, element, plaats, uiterste) zet die plaatsing als gewone belasting op het model, zodat de hele constructie in die stand te zien is.",
     "De uitkomst van het geval is precies het maximum uit de omhullende; de som van de reacties is de verkeerslast die met de hand is opgeteld."),
    (bearings.line_rocker, "Lijntaats onder verticale en horizontale last",
     "Een plak van volume-elementen (vlakke rek): een cilindrisch bovendeel op een vlakke plaat met vlakcontact, wrijving en een aanslag. Een niet-lineaire taak met sequence rekent de gevallen na elkaar: eerst V, dan H erbij in twee stappen, dan H weer weg. Elk geval bevat de totale belasting op dat moment.",
     "contact_force: de druk over de contactbreedte volgt Hertz; solid_stress op de as volgt McEwen. Bij H = 0,1 V blijft het contact kleven, bij 0,3 V schuift het tot de aanslag en blijft na ontlasten een verschuiving over."),
    (bearings.roller_bearing, "Stalen roloplegging met twee afgeplatte rollen",
     "Twee afgeplatte rollen tussen twee platen, vier contacten. De bovenplaat is star gekoppeld aan een masterknoop waarop de last staat, zodat de last als een stijf bovendeel inleidt.",
     "Per contact de contactbreedte en de piekdruk volgens Hertz voor een cilinder op een vlak; elke rol draagt de halve last."),
    (bearings.spherical_pivot, "Punttaats: bolvormig deel in een kom",
     "Een half model van volume-elementen met een symmetrievlak: een bol met R = 200 mm in een kom met R = 220 mm. Eerst de verticale last, daarna de horizontale last erbij, met wrijving.",
     "De straal van het contactvlak en de piekdruk volgens Hertz voor bijna passende bollen, en de reacties."),
    (bolts.bolt_in_tapped_hole, "Bout M24 10.9 in een tapgat, getrokken tot bezwijken",
     "Een sector van 5° van volume-elementen: de bout en de plaat met de draad als groeven (zonder spoed), contact met wrijving op de draadflanken, plasticiteit in beide materialen. Een niet-lineaire taak met sequence trekt de bovenkant van de bout in stappen omhoog (SupportDisplacementLoad); de plaat steunt op een ring op zijn bovenkant.",
     "node_reaction op de bovenkant van de bout maal 360/5 is de kracht in de bout; die loopt op tot een plateau: de plastische instorting. solid_plastic_strain laat zien waar de bout bezwijkt."),
    (truss_bridge.truss_bridge_project, "Vakwerkbrug met twee knopen als plaatmodel",
     "Eén pakket met drie Analysis Models: de brug als staven en twee knopen als membranen (tri6). De taken van de knopen zijn submodellen: de linker snede volgt de verplaatsingen van de brug, de andere sneden krijgen de snedekrachten (force_nodes), en de dwarsdrager en het windverband zijn belastingen op de knoop (loads). Voor verkeer drijft de maatgevende verkeersstand (traffic_state) het submodel aan.",
     "De reacties, de dwarskracht in een veld onder een puntlast, de verkeerskracht in de eerste diagonaal, en in de knopen de normaalkracht in de staafstroken gelijk aan de staafkracht uit het staafmodel."),
    (shells.pinched_hemisphere, "Gekromde schaalelementen: halve bol met puntlasten (MITC4, MITC9)",
     "Een kwart halve bol met een gat van 18°, belast door twee radiale puntlasten. De schaaleigenschap kiest het element met de uitbreiding osmf_solver.shell_formulation: mitc4 bij quad4, mitc9 bij quad9. Zonder die sleutel rekent het vlakke element.",
     "De verplaatsing onder de last (node_displacement, ux in de belaste knoop) moet 0,0924 zijn."),
    (shells.solid_shell_hemisphere, "Solid-shell: dezelfde halve bol met één laag hex8-elementen",
     "Elke knoop van de schaal wordt twee knopen, op de binnen- en de buitenkant; daartussen één hex8 dik. Knopen 1-4 liggen op de ene kant, 5-8 op de andere. De volume-eigenschap kiest het element met osmf_solver.solid_formulation: solid_shell. Lasten en opleggingen staan op beide knopen van een vezel.",
     "Het gemiddelde van ux in de twee belaste knopen moet 0,0924 zijn; solid_stress op de knopen geeft de spanningen aan de binnen- en buitenkant."),
    (rivets.riveted_flange, "Geklonken flenzen: krachtsverdeling over de rijen en de piekspanning bij het eerste gat",
     "Twee lineair statische modellen per flens. Het eerste is het platenmodel dat de paper aanbeveelt: de ply en de strips als membranen (quad8) boven elkaar op hetzelfde net, de klinknagels als spring2 tussen twee knopen op dezelfde plek, met de stijfheid van Maljaars e.a. (2024) in x en y. De strip zit aan het einde vast, de ply wordt aan het andere einde getrokken. Het tweede model (pin_loaded_flange) is alleen de ply met de eerste rij gaten, als membraan met een O-net om elk gat; in elk gat zit een elastische pen die via veren met gedrag compression_only tegen de rand van het gat drukt, zonder wrijving of klemkracht.",
     "spring_force: de kracht per klinknagel; de som per rij gedeeld door de getrokken kracht is het aandeel van de rij. shell_force rond het gat van de eerste rij: de grootste hoofdspanning aan de rand gedeeld door de spanning in de netto doorsnede is K_t,pin."),
    (fracture.necking_bar, "Taaie breuk: insnoerende staaf en bout M16 8.8 in trek",
     "Niet-lineaire taken met material en geometric (large_displacement) en de Material-uitbreidingen hardening_curve (ware spanning tegen plastische rek), finite_strain (grote rekken) en fracture (schade-index). Staaf en bout zijn sectoren van 5° van volume-elementen, met verplaatsingssturing (SupportDisplacementLoad) in een reeks gevallen met sequence. De schade-index wordt per integratiepunt opgeteld en als solid_damage weggeschreven; elementen worden niet verwijderd.",
     "node_reaction op het getrokken einde maal 72 is de kracht. Staaf: het maximum gelijk aan treksterkte maal doorsnede. Bout: de grootste kracht en de verplaatsing waarbij de schade-index 1 wordt, tegen tabel 1 van Yang, Veljkovic en Liu (2021)."),
    (idea_welds.lap_joint, 'Overlapverbinding met flankende en kopse hoeklassen (IDEA 4.1)',
     'De platen zijn quad4-schalen met von Mises-plasticiteit in 9 lagen (verstevigingsmodulus E/10000). Elke las is een rij veren met osmf_solver.connector type weld: elastisch-plastisch met de richtingsmethode van EN 1993-1-8; de las bezwijkt bij 5 % plastische rek. De taak is niet-lineair met laststuring tot 1,3 keer de verwachte weerstand en osmf_solver.limit: de berekening stopt waar de eerste plaat of las 5 % rek haalt. De ontwerpweerstand is de lastfactor bij die stop maal de last.',
     'De lastfactor van het geval staat in de attributen van het geval (load_factor); connector_check geeft per las en bout de benutting, de plastische rek en de krachten, shell_plastic_strain de rek in de platen.'),
    (idea_welds.angle_joint, 'Hoekprofiel met lassen aan een knoopplaat (IDEA 4.2)',
     'De platen zijn quad4-schalen met von Mises-plasticiteit in 9 lagen (verstevigingsmodulus E/10000). Elke las is een rij veren met osmf_solver.connector type weld: elastisch-plastisch met de richtingsmethode van EN 1993-1-8; de las bezwijkt bij 5 % plastische rek. De taak is niet-lineair met laststuring tot 1,3 keer de verwachte weerstand en osmf_solver.limit: de berekening stopt waar de eerste plaat of las 5 % rek haalt. De ontwerpweerstand is de lastfactor bij die stop maal de last.',
     'De lastfactor van het geval staat in de attributen van het geval (load_factor); connector_check geeft per las en bout de benutting, de plastische rek en de krachten, shell_plastic_strain de rek in de platen.'),
    (idea_welds.fin_plate, 'Gelaste lipplaat onder buiging (IDEA 4.3)',
     'De platen zijn quad4-schalen met von Mises-plasticiteit in 9 lagen (verstevigingsmodulus E/10000). Elke las is een rij veren met osmf_solver.connector type weld: elastisch-plastisch met de richtingsmethode van EN 1993-1-8; de las bezwijkt bij 5 % plastische rek. De taak is niet-lineair met laststuring tot 1,3 keer de verwachte weerstand en osmf_solver.limit: de berekening stopt waar de eerste plaat of las 5 % rek haalt. De ontwerpweerstand is de lastfactor bij die stop maal de last.',
     'De lastfactor van het geval staat in de attributen van het geval (load_factor); connector_check geeft per las en bout de benutting, de plastische rek en de krachten, shell_plastic_strain de rek in de platen.'),
    (idea_welds.beam_to_column, 'Gelaste balk-kolomverbinding (IDEA 4.4)',
     'De platen zijn quad4-schalen met von Mises-plasticiteit in 9 lagen (verstevigingsmodulus E/10000). Elke las is een rij veren met osmf_solver.connector type weld: elastisch-plastisch met de richtingsmethode van EN 1993-1-8; de las bezwijkt bij 5 % plastische rek. De taak is niet-lineair met laststuring tot 1,3 keer de verwachte weerstand en osmf_solver.limit: de berekening stopt waar de eerste plaat of las 5 % rek haalt. De ontwerpweerstand is de lastfactor bij die stop maal de last.',
     'De lastfactor van het geval staat in de attributen van het geval (load_factor); connector_check geeft per las en bout de benutting, de plastische rek en de krachten, shell_plastic_strain de rek in de platen.'),
    (idea_welds.plate_to_box, 'Plaat gelast op een kokerprofiel (IDEA 4.5)',
     'De platen zijn quad4-schalen met von Mises-plasticiteit in 9 lagen (verstevigingsmodulus E/10000). Elke las is een rij veren met osmf_solver.connector type weld: elastisch-plastisch met de richtingsmethode van EN 1993-1-8; de las bezwijkt bij 5 % plastische rek. De taak is niet-lineair met laststuring tot 1,3 keer de verwachte weerstand en osmf_solver.limit: de berekening stopt waar de eerste plaat of las 5 % rek haalt. De ontwerpweerstand is de lastfactor bij die stop maal de last.',
     'De lastfactor van het geval staat in de attributen van het geval (load_factor); connector_check geeft per las en bout de benutting, de plastische rek en de krachten, shell_plastic_strain de rek in de platen.'),
    (idea_bolts.t_stub, 'T-stuk met bouten op trek (IDEA 5.1)',
     'De platen zijn quad4-schalen met von Mises-plasticiteit. De bouten zijn veren met osmf_solver.connector type bolt: trek alleen op trek, afschuiving bilineair; de benutting volgt tabel 3.4 van EN 1993-1-8 (trek, afschuiving, interactie, stuik, doorpons). Platen die tegen elkaar drukken zijn verbonden met veren die alleen druk opnemen. De berekening stopt bij 100 % benutting van een bout, 5 % rek in een plaat of las (osmf_solver.limit).',
     'De lastfactor van het geval staat in de attributen van het geval (load_factor); connector_check geeft per las en bout de benutting, de plastische rek en de krachten, shell_plastic_strain de rek in de platen.'),
    (idea_bolts.splice, 'Overlapverbinding met bouten op afschuiving (IDEA 5.2)',
     'De platen zijn quad4-schalen met von Mises-plasticiteit. De bouten zijn veren met osmf_solver.connector type bolt: trek alleen op trek, afschuiving bilineair; de benutting volgt tabel 3.4 van EN 1993-1-8 (trek, afschuiving, interactie, stuik, doorpons). Platen die tegen elkaar drukken zijn verbonden met veren die alleen druk opnemen. De berekening stopt bij 100 % benutting van een bout, 5 % rek in een plaat of las (osmf_solver.limit).',
     'De lastfactor van het geval staat in de attributen van het geval (load_factor); connector_check geeft per las en bout de benutting, de plastische rek en de krachten, shell_plastic_strain de rek in de platen.'),
    (idea_bolts.slip_resistant_splice, 'Voorgespannen glijvaste verbinding (IDEA 5.6)',
     'De platen zijn quad4-schalen met von Mises-plasticiteit. De bouten zijn veren met osmf_solver.connector type bolt: trek alleen op trek, afschuiving bilineair; de benutting volgt tabel 3.4 van EN 1993-1-8 (trek, afschuiving, interactie, stuik, doorpons). Platen die tegen elkaar drukken zijn verbonden met veren die alleen druk opnemen. De berekening stopt bij 100 % benutting van een bout, 5 % rek in een plaat of las (osmf_solver.limit).',
     'De lastfactor van het geval staat in de attributen van het geval (load_factor); connector_check geeft per las en bout de benutting, de plastische rek en de krachten, shell_plastic_strain de rek in de platen.'),
    (idea_bolts.end_plate_splice, 'Kopplaatstuik van een balk (IDEA 5.5)',
     'De platen zijn quad4-schalen met von Mises-plasticiteit. De bouten zijn veren met osmf_solver.connector type bolt: trek alleen op trek, afschuiving bilineair; de benutting volgt tabel 3.4 van EN 1993-1-8 (trek, afschuiving, interactie, stuik, doorpons). Platen die tegen elkaar drukken zijn verbonden met veren die alleen druk opnemen. De berekening stopt bij 100 % benutting van een bout, 5 % rek in een plaat of las (osmf_solver.limit).',
     'De lastfactor van het geval staat in de attributen van het geval (load_factor); connector_check geeft per las en bout de benutting, de plastische rek en de krachten, shell_plastic_strain de rek in de platen.'),
    (idea_frames.portal_eaves_welded, 'Gelaste portaalhoek (IDEA 9.1)',
     'De platen zijn quad4-schalen met von Mises-plasticiteit in 9 lagen (verstevigingsmodulus E/10000). Elke las is een rij veren met osmf_solver.connector type weld: elastisch-plastisch met de richtingsmethode van EN 1993-1-8; de las bezwijkt bij 5 % plastische rek. De taak is niet-lineair met laststuring tot 1,3 keer de verwachte weerstand en osmf_solver.limit: de berekening stopt waar de eerste plaat of las 5 % rek haalt. De ontwerpweerstand is de lastfactor bij die stop maal de last.',
     'De lastfactor van het geval staat in de attributen van het geval (load_factor); connector_check geeft per las en bout de benutting, de plastische rek en de krachten, shell_plastic_strain de rek in de platen.'),
    (idea_bases.base_plate_compression, 'Voetplaat onder een kolom op druk (IDEA 8.1)',
     'De voetplaat en de kolom zijn quad4-schalen met von Mises-plasticiteit; de lassen zijn veren met osmf_solver.connector type weld. Onder elke knoop van de voetplaat zit een grondveer die alleen druk opneemt (Winkler). De betoncontrole gebeurt na de berekening, zoals in het boek: de drukkracht over het effectieve oppervlak tegen f_jd.',
     'De lastfactor van het geval staat in de attributen van het geval (load_factor); connector_check geeft per las en bout de benutting, de plastische rek en de krachten, shell_plastic_strain de rek in de platen. spring_force geeft de kracht in elke veer, dus de betondruk maal het oppervlak van de veer.'),
    (idea_frames.portal_eaves_bolted, 'Geboute portaalhoek met kopplaat (IDEA 9.2)',
     'Ligger, kopplaat, kolom en verstijvingen zijn quad4-schalen met von Mises-plasticiteit. De kopplaat ligt tegen de kolomflens met contact (alleen druk). Elke bout is een veer met osmf_solver.connector type bolt tussen de gaten van kopplaat en kolomflens: trek alleen op trek, afschuiving bilineair, benutting volgens tabel 3.4 van EN 1993-1-8. De lassen van ligger aan kopplaat zijn veren type weld. De berekening stopt bij 100 % benutting van een bout of 5 % rek in een plaat of las.',
     'De lastfactor van het geval staat in de attributen van het geval (load_factor); connector_check geeft per las en bout de benutting, de plastische rek en de krachten, shell_plastic_strain de rek in de platen.'),
    (idea_frames.eaves_stiffness_welded, 'Stijfheid van een gelaste hoekverbinding (IDEA 10.1)',
     'Twee pakketten met hetzelfde model: één tot de grens van 5 % rek, één tot 2/3 van de weerstand voor de stijfheid. De rotatie van de verbinding volgt uit de verplaatsingen van de flenzen van ligger en kolom op enige afstand van de verbinding, gecorrigeerd voor de buiging van de staven.',
     'De lastfactor van het geval staat in de attributen van het geval (load_factor); connector_check geeft per las en bout de benutting, de plastische rek en de krachten, shell_plastic_strain de rek in de platen.'),
    (idea_frames.eaves_capacity_welded, 'Rotatiecapaciteit van een gelaste hoekverbinding (IDEA 11.1)',
     'Hetzelfde soort model, maar osmf_solver.limit staat op 15 % plastische rek in de platen: zo ver laat het boek de platen vervormen om de rotatiecapaciteit te vinden. De lassen stoppen nog steeds bij 5 %.',
     'De lastfactor van het geval staat in de attributen van het geval (load_factor); connector_check geeft per las en bout de benutting, de plastische rek en de krachten, shell_plastic_strain de rek in de platen.'),
    (idea_bolts.minor_axis_end_plate, 'Kopplaat op het lijf van een kolom, zwakke as (IDEA 5.3)',
     'De platen zijn quad4-schalen met von Mises-plasticiteit (verdeling volgens het standaardnet van IDEA: 8 elementen over de hoogte van een staaf, 16 over een kopplaat). De bouten zijn veren met osmf_solver.connector type bolt: trek alleen op trek, afschuiving bilineair, benutting volgens tabel 3.4 van EN 1993-1-8. Platen die tegen elkaar drukken zijn verbonden met veren die alleen druk opnemen. De berekening stopt bij 100 % benutting van een bout of 5 % rek in een plaat of las (osmf_solver.limit).',
     'De lastfactor van het geval staat in de attributen van het geval (load_factor); connector_check geeft per las en bout de benutting, de plastische rek en de krachten, shell_plastic_strain de rek in de platen.'),
    (idea_bolts.rhs_end_plate_splice, 'Kopplaatstuik van een kokerprofiel (IDEA 5.4)',
     'De platen zijn quad4-schalen met von Mises-plasticiteit (verdeling volgens het standaardnet van IDEA: 8 elementen over de hoogte van een staaf, 16 over een kopplaat). De bouten zijn veren met osmf_solver.connector type bolt: trek alleen op trek, afschuiving bilineair, benutting volgens tabel 3.4 van EN 1993-1-8. Platen die tegen elkaar drukken zijn verbonden met veren die alleen druk opnemen. De berekening stopt bij 100 % benutting van een bout of 5 % rek in een plaat of las (osmf_solver.limit).',
     'De lastfactor van het geval staat in de attributen van het geval (load_factor); connector_check geeft per las en bout de benutting, de plastische rek en de krachten, shell_plastic_strain de rek in de platen.'),
    (idea_bolts.block_shear, 'Blokscheuren van een knoopplaat (IDEA 5.7)',
     'Twee pakketten van dezelfde knoopplaat: één met een stijve ring om elk boutgat (standaard), één waarin de bout alleen tegen de gatrand drukt (osmf_solver.connector contact_edge: veren die alleen druk opnemen tussen het hart van de bout en de knopen van de gatrand). De plaat is een quad4-schaal met von Mises-plasticiteit; de berekening stopt bij 5 % rek.',
     'De lastfactor van het geval staat in de attributen van het geval (load_factor); connector_check geeft per las en bout de benutting, de plastische rek en de krachten, shell_plastic_strain de rek in de platen.'),
    (idea_bolts.four_bolts_in_row, 'Vier bouten naast elkaar in een kopplaat (IDEA 5.8)',
     'De platen zijn quad4-schalen met von Mises-plasticiteit (verdeling volgens het standaardnet van IDEA: 8 elementen over de hoogte van een staaf, 16 over een kopplaat). De bouten zijn veren met osmf_solver.connector type bolt: trek alleen op trek, afschuiving bilineair, benutting volgens tabel 3.4 van EN 1993-1-8. Platen die tegen elkaar drukken zijn verbonden met veren die alleen druk opnemen. De berekening stopt bij 100 % benutting van een bout of 5 % rek in een plaat of las (osmf_solver.limit).',
     'De lastfactor van het geval staat in de attributen van het geval (load_factor); connector_check geeft per las en bout de benutting, de plastische rek en de krachten, shell_plastic_strain de rek in de platen.'),
    (idea_buckling.slender_column_web, 'Plooien van een slank kolomlijf (IDEA 6.2)',
     'Twee taken op hetzelfde model: een niet-lineaire taak (materiaal, 5 % rek) voor het plastische moment M<sub>ult,k</sub>, en een knikanalyse (linear_buckling) voor het kritieke moment M<sub>cr</sub>. Daaruit volgt de weerstand met bijlage B van EN 1993-1-5: λ = √(M<sub>ult</sub>/M<sub>cr</sub>), ρ uit de kromme met α = 0,34, M<sub>Rd</sub> = ρ M<sub>ult</sub>.',
     'De lastfactor van het niet-lineaire geval (load_factor) en de eerste eigenwaarde van de knikanalyse (buckling_factor); de knikvorm staat in node_displacement van het knikgeval.'),
    (idea_buckling.slender_web_stiffener, 'Plooien van een slanke verstijving (IDEA 6.3)',
     'Als 6.2: een niet-lineaire taak voor M<sub>ult,k</sub> en een knikanalyse voor M<sub>cr</sub>, met de procedure van bijlage B van EN 1993-1-5. Extra pakketten met de knikanalyse voor verstijvingen van 4, 5 en 6 mm.',
     'De lastfactor van het niet-lineaire geval (load_factor) en de eerste eigenwaarde van de knikanalyse (buckling_factor).'),
    (idea_hollow.shs_t_joint, 'T-verbinding van kokerprofielen (IDEA 7.2.2)',
     'Koker en diagonaal zijn quad4-schalen met von Mises-plasticiteit, rondom gelast. De berekening stopt bij 5 % rek of bij een indrukking van de bovenwand van 3 % van de breedte van de koker (osmf_solver.limit deformation: het verschil van de verplaatsing tussen het midden van de wand en de hoek op dezelfde doorsnede).',
     'De lastfactor (load_factor) en het attribuut stopped_by van het geval: welke grens de berekening stopte.'),
    (idea_hollow.shs_x_joint, 'X-verbinding van kokerprofielen (IDEA 7.2.3)',
     'Als 7.2.2, met een tweede diagonaal aan de onderkant: de kracht gaat door de koker heen. Stop bij 5 % rek of 3 % b<sub>0</sub> indrukking.',
     'De lastfactor (load_factor) en het attribuut stopped_by van het geval.'),
    (idea_hollow.rhs_on_i_chord, 'Kokerprofiel gelast op een I-profiel (IDEA 7.4)',
     'Een koker op de flens van een HEB-ligger, rondom gelast, op druk. quad4-schalen met von Mises-plasticiteit en het standaardnet van IDEA; stop bij 5 % rek.',
     'De lastfactor van het geval staat in de attributen van het geval (load_factor); connector_check geeft per las en bout de benutting, de plastische rek en de krachten, shell_plastic_strain de rek in de platen.'),
    (idea_bases.base_plate_strong_axis, 'Voetplaat onder normaalkracht en moment, sterke as (IDEA 8.2)',
     'De voetplaat en de kolom zijn quad4-schalen met von Mises-plasticiteit; de ankers zijn veren type bolt naar de vaste wereld met de stijfheid van hun vrije lengte; het beton is een bed van veren die alleen druk opnemen. Elk pakket is een reeks (osmf_solver.sequence): eerst de normaalkracht, dan het moment erbij. Over de momenten wordt geïnterpoleerd tot de benutting 1 is.',
     'De lastfactor per geval, connector_check voor ankers en lassen, spring_force voor de betondruk.'),
    (idea_bases.base_plate_weak_axis, 'Voetplaat onder normaalkracht en moment, zwakke as (IDEA 8.3)',
     'Als 8.2, met het moment om de zwakke as van de kolom.',
     'De lastfactor per geval, connector_check voor ankers en lassen, spring_force voor de betondruk.'),
    (idea_bases.base_plate_stiffness, 'Stijfheid van een kolomvoet (IDEA 10.3)',
     'Het model van 8.2 met de afmetingen van de proef van MERLION, onder N = -400 kN en een groeiend moment. De rotatie van de voet volgt uit de verplaatsingen van de kolomflenzen boven de voetplaat, gecorrigeerd voor de buiging van de kolom.',
     'De rotatie bij elk moment; daaruit de secantstijfheid.'),
    (idea_frames.eaves_stiffness_bolted, 'Stijfheid van een geboute hoekverbinding (IDEA 10.2)',
     'Het model van 9.2 met de maten van 10.2: twee pakketten, één tot de grens en één tot 2/3 van de weerstand voor de secantstijfheid.',
     'De lastfactor van het geval staat in de attributen van het geval (load_factor); connector_check geeft per las en bout de benutting, de plastische rek en de krachten, shell_plastic_strain de rek in de platen.'),
    (idea_frames.eaves_capacity_bolted, 'Rotatiecapaciteit van een geboute hoekverbinding (IDEA 11.2)',
     'Een geboute hoekverbinding met bouten M27 10.9; osmf_solver.limit staat op 15 % rek in de platen, zoals het boek voor de rotatiecapaciteit doet. Bouten stoppen bij 100 %.',
     'De lastfactor van het geval staat in de attributen van het geval (load_factor); connector_check geeft per las en bout de benutting, de plastische rek en de krachten, shell_plastic_strain de rek in de platen.'),
]


def _book_order(examples):
    """The IDEA StatiCa examples in the order of the book's sections, after the other examples."""
    import re
    key = lambda e: tuple(int(x) for x in re.search(r"\(IDEA ([\d.]+)\)", e[1]).group(1).split("."))
    other = [e for e in examples if "(IDEA " not in e[1]]
    return other + sorted((e for e in examples if "(IDEA " in e[1]), key=key)


EXAMPLES = _book_order(EXAMPLES)


def picture(pkg, width=170 * mm, height=60 * mm):
    """The Analysis Models of a package drawn in the plane of their two largest dimensions."""
    d = Drawing(width, height)
    segs, pts = [], []
    for am in pkg.analysis_models.values():
        X = np.asarray(am.xyz, float)
        for e in am.elements:
            idx = [am.node_index[n] for n in e["nodes"]]
            shp = e["shape"]
            if shp.startswith(("beam", "spring")) and len(idx) == 2:
                segs.append((X[idx[0]], X[idx[1]], 1.0))
            elif shp.startswith(("tri", "quad")):
                nc = 3 if shp.startswith("tri") else 4
                segs += [(X[idx[a]], X[idx[(a + 1) % nc]], 0.35) for a in range(nc)]
            else:
                edges = {"tet": [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)], "hex": [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)],
                         "wed": [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)], "pyr": [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)]}.get(shp[:3], [])
                segs += [(X[idx[a]], X[idx[b]], 0.25) for a, b in edges]
        for i, s in enumerate(am.supports):
            if s:
                pts.append(X[i])
    if not segs:
        return d
    allp = np.array([p for s in segs for p in s[:2]])
    ext = allp.max(axis=0) - allp.min(axis=0)
    ax = sorted(np.argsort(-ext)[:2])
    if ext[2] > 1e-9 and 2 not in ax:
        pass
    lo = allp[:, ax].min(axis=0)
    span = np.maximum(allp[:, ax].max(axis=0) - lo, 1e-9)
    sc = min((width - 10) / span[0], (height - 10) / span[1])
    off = [(width - sc * span[0]) / 2, (height - sc * span[1]) / 2]
    m = lambda p: (off[0] + sc * (p[ax[0]] - lo[0]), off[1] + sc * (p[ax[1]] - lo[1]))
    if len(segs) > 6000:
        segs = segs[::len(segs) // 6000 + 1]
    for a, b, w in segs:
        (x0, y0), (x1, y1) = m(a), m(b)
        d.add(Line(x0, y0, x1, y1, strokeColor=INK, strokeWidth=w))
    for p in pts[:400]:
        x, y = m(p)
        d.add(Circle(x, y, 1.6, fillColor=ACC, strokeColor=ACC))
    return d, "xyz"[ax[0]] + "-" + "xyz"[ax[1]]


def contents(pkg):
    rows = [["Analysis Model", "Knopen", "Elementen", "Opleggingen"]]
    for am in pkg.analysis_models.values():
        kinds = {}
        for e in am.elements:
            kinds[e["shape"]] = kinds.get(e["shape"], 0) + 1
        rows.append([am.raw["analysis_model"].get("name", ""), str(am.n_nodes), ", ".join(f"{n} {k}" for k, n in sorted(kinds.items())), str(sum(1 for s in am.supports if s))])
    tasks = [["Taak", "Soort", "Gevallen"]]
    cases = {c["id"]: c.get("name", "") for c in pkg.calculations.get("analysis_cases", [])}
    for t in pkg.calculations.get("analysis_tasks", []):
        at = t["analysis_type"]
        extra = [k for k in ("geometric", "material", "time_dependent") if at.get(k)]
        tasks.append([t.get("name", ""), at["kind"] + (" (" + ", ".join(extra) + ")" if extra else ""), P(", ".join(cases.get(c, "") for c in t.get("cases", []))[:300], small)])
    return rows, tasks


# every check of the examples built in this process (for a report from the same runs)
ROWS = []

# examples that also run related benchmarks (their checks, packages and figures go in the same document)
EXTRA = {"line_rocker": [bearings.line_rocker_rolling], "roller_bearing": [bearings.roller_bearing_rolling],
         "spherical_pivot": [bearings.spherical_pivot_shear], "riveted_flange": [rivets.pin_loaded_flange],
         "necking_bar": [fracture.finite_strain_bar, fracture.necking_bar_hex20, fracture.bolt_tension_130,
                         fracture.bolt_tension_141]}


def _figure(path, caption):
    from PIL import Image as PILImage
    w, h = PILImage.open(path).size
    width = 174 * mm
    if width * h / w > 190 * mm:                              # a tall figure: limited by its height
        width = 190 * mm * w / h
    return KeepTogether([Image(str(path), width=width, height=width * h / w), Spacer(1, 1.5 * mm), P(caption, small), Spacer(1, 4 * mm)])


def _detail(name, figs):
    """The extended description of an example: sections from example_texts.DETAIL with the figures they name."""
    from .example_texts import DETAIL
    story = []
    for item in DETAIL.get(name, []):
        head, paras, names = item[0], item[1], (item[2] if len(item) > 2 else [])
        story.append(P(head, h1))
        for t in paras:
            story.append(P(t, body))
        for n in names:
            if n in figs:
                story.append(_figure(*figs[n]))
    return story


def build(folder, names=None):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    index = ["# Voorbeeldenbibliotheek", "", "Elk voorbeeld is een map met een of meer OSMF-pakketten (.smf) en een pdf met de opzet, de werking en de verwachte uitkomsten.",
             "De bibliotheek wordt gemaakt met `python -m benchmarks.examples <map>` in `tools/python`; de verwachte waarden worden daarbij opnieuw gerekend en gecontroleerd.", "",
             "| Nr | Voorbeeld | Pakketten | Controles |", "|---|---|---|---|"]
    bad = 0
    try:
        from . import figures_cbfem
        figures_cbfem.register()                 # before the runs: the CBFEM benchmarks keep their runs for the figures
    except ImportError:
        pass
    for k, (fn, ttl, how, look) in enumerate(EXAMPLES, start=1):
        if names and fn.__name__ not in names:
            continue
        t0 = time.time()
        start = len(WRITTEN)
        rows = fn()
        for extra in EXTRA.get(fn.__name__, []):
            rows = rows + extra()
        for r in rows:
            r.setdefault("function", fn.__name__)
        ROWS.extend(rows)
        files = sorted(set(WRITTEN[start:]))
        slug = f"{k:02d}-{fn.__name__.replace('_', '-')}"
        dst = folder / slug
        if dst.exists():
            shutil.rmtree(dst)
        dst.mkdir()
        figs = {}
        try:
            from . import figures
            for f in [fn] + EXTRA.get(fn.__name__, []):
                if f.__name__ in figures.FIGURES:
                    try:
                        for path, cap in figures.FIGURES[f.__name__](f, dst):
                            figs[Path(path).stem] = (path, cap)
                    except Exception:                       # a figure must not cost the document
                        import traceback
                        traceback.print_exc()
        except ImportError:
            print("matplotlib is not installed: the example is written without figures", flush=True)
        for p in files:
            shutil.copy(p, dst / p.name)
        bad += sum(not r["ok"] for r in rows)
        what = TEXT.get(fn.__name__, ("", ttl, ""))[2]
        story = [P(f"Voorbeeld {k}", ParagraphStyle_small()), P(ttl, title), Spacer(1, 2 * mm),
                 P("Wat erin zit", h1), P(what, body)]
        story += _detail(fn.__name__, figs)
        from .example_texts import DETAIL
        if figs and fn.__name__ not in DETAIL:
            # no extended description: all figures in the order they were made
            story.append(P("Uitkomsten in beeld", h1))
            for path, cap in figs.values():
                story.append(_figure(path, cap))
        if figs:
            story.append(P("De rekenpakketten", h1))
        for p in files[:3]:
            pkg = read_package(p)
            pic = picture(pkg)
            story.append(P(f"<b>{p.name}</b>", body))
            if isinstance(pic, tuple):
                story += [pic[0], P(f"Het rekenmodel in het vlak {pic[1]}; de stippen zijn opgelegde knopen.", small), Spacer(1, 2 * mm)]
            a, b = contents(pkg)
            story += [table(a, [50 * mm, 20 * mm, 80 * mm, 24 * mm]), Spacer(1, 2 * mm), table(b, [50 * mm, 50 * mm, 74 * mm]), Spacer(1, 3 * mm)]
        if len(files) > 3:
            story.append(P("Verder in deze map, met dezelfde opzet: " + ", ".join(p.name for p in files[3:]) + ".", body))
        story += [P("Hoe het werkt", h1), P(how, body), P("Zelf rekenen", h2),
                  P(f"<font face='{FONT}'>osmf-solve {files[0].name if files else '<pakket>.smf'} -o resultaten/</font> schrijft per taak een .smr (HDF5) in de map resultaten, met een kopie van het pakket waarin de gevallen als gerekend staan. "
                    f"<font face='{FONT}'>osmf-validate</font> controleert pakket en resultaten tegen de specificatie.", body),
                  P("Wat eruit moet komen", h1), P(look, body), bench_table(rows), Spacer(1, 3 * mm)]
        notes = list(dict.fromkeys(r["note"] for r in rows if r.get("note")))
        srcs = list(dict.fromkeys(r["source"] for r in rows if r.get("source")))
        if srcs:
            story.append(P("Referentie: " + "; ".join(srcs) + ".", small))
        for n in notes:
            story.append(Paragraph(n, bullet, bulletText="•"))
        story.append(Spacer(1, 4 * mm))
        story.append(P(f"Gemaakt op {datetime.date.today().isoformat()} met osmf-solve. De namen van grootheden en modellen zijn Engels, zoals in de specificatie.", small))
        doc = SimpleDocTemplate(str(dst / f"{slug}.pdf"), pagesize=A4, leftMargin=18 * mm, rightMargin=18 * mm, topMargin=16 * mm, bottomMargin=16 * mm, title=ttl)
        doc.build(story)
        index.append(f"| {k} | [{ttl}]({slug}/{slug}.pdf) | {len(files)} | {len(rows)}{'' if all(r['ok'] for r in rows) else ' (niet alle binnen tolerantie)'} |")
        print(f"{slug}: {len(files)} packages, {len(rows)} checks, {time.time() - t0:.0f} s", flush=True)
    if not names:
        (folder / "README.md").write_text("\n".join(index) + "\n", encoding="utf-8")
    return bad


def ParagraphStyle_small():
    from reportlab.lib.styles import ParagraphStyle
    return ParagraphStyle("kicker", parent=small, textColor=ACC, fontSize=9)


if __name__ == "__main__":
    sys.exit(1 if build(sys.argv[1] if len(sys.argv) > 1 else "examples-library", sys.argv[2:] or None) else 0)
