"""Extended descriptions of the larger examples (Dutch, for the owner): DETAIL[function name] = [(heading,
[paragraphs], [figure names])]. The figures come from `benchmarks.figures`; a name is the stem of the PNG file."""

DETAIL = {
    "truss_bridge_project": [
        ("Waarom dit voorbeeld", [
            "Een vakwerkbrug wordt bijna altijd als staafmodel gerekend: elke staaf een lijn, elke knoop een punt. Dat geeft de krachten in de "
            "staven goed, maar zegt niets over de knoopplaten waar de staven samenkomen. Daar zitten bij oude geklonken bruggen de spanningspieken "
            "en de vermoeiingsproblemen. Een volledig plaatmodel van de hele brug is te groot en te traag om mee te ontwerpen.",
            "Submodellering lost dat op: het staafmodel rekent de hele brug, en een fijn plaatmodel van één knoop krijgt op zijn sneden de "
            "uitkomsten van het staafmodel. Dit voorbeeld laat de hele keten zien in één pakket: het staafmodel, de verkeersbelasting volgens "
            "belastingmodel 1, de verkeersstand die voor een knoop maatgevend is, en twee knopen als plaatmodel."]),
        ("De brug", [
            "Een N-vakwerk van 60 m: tien velden van 6 m, 7 m hoog, met de hoofdliggers 8 m uit elkaar. De onderrand, de bovenrand, de diagonalen "
            "en de verticalen zijn elk opgebouwd uit twee platen, één aan elke kant van het vlak van het vakwerk (een <i>geometry Section</i> met "
            "twee delen). Om de 6 m ligt een dwarsdrager (I 900), daarop vier langsliggers (I 450) die aan beide einden scharnieren. Onder het dek "
            "en tussen de bovenranden ligt een kruisverband van hoekstalen die alleen normaalkracht opnemen (<i>bar</i>).",
            "De opleggingen zijn een vast punt, een punt dat in de lengte kan schuiven, een punt dat dwars kan schuiven en een punt dat in beide "
            "richtingen kan schuiven: de brug is statisch bepaald opgelegd en kan vrij uitzetten.",
            "Belastingen: het eigen gewicht van alle staven (uit de dichtheid), 3 kN/m² voor dek en slijtlaag als vrije vlaklast op de "
            "<i>Load Plane</i> van het dek, een puntlast van 100 kN op de tweede dwarsdrager voor een controle met de hand, en belastingmodel 1 "
            "van EN 1991-2 op een rijbaan van 7 m. De vrije lasten worden met de hefboomregel over de langsliggers en dwarsdragers verdeeld."],
         ["brug-overzicht"]),
        ("Verkeer en de maatgevende stand", [
            "De taak <i>traffic</i> rekent voor elke staaf het invloedsvlak over de rijbaan uit: de kracht in die staaf als een last van 1 N op "
            "een punt van het raster staat (1 m in de lengte, 0,5 m dwars). Op een rijbaan van 7 m passen twee stroken van 3 m en een restbreedte "
            "van 1 m. De rekenkern zoekt per uitkomst de ongunstigste ligging en nummering van de stroken, de plaats van de tandemstelsels en het "
            "deel van de stroken waar de gelijkmatige last ongunstig werkt.",
            "Een omhullende zegt alleen hoe groot de kracht in één staaf maximaal wordt. Voor een knoop is meer nodig: alle staven die in de knoop "
            "samenkomen moeten de krachten hebben van dezelfde verkeersstand. Daarvoor is er het belastingsgeval met de uitbreiding "
            "<i>traffic_state</i>. Het neemt de maatgevende stand van één uitkomst (hier de trek in de eerste diagonaal voor K1 en de trek in de "
            "onderrand van veld 5 voor K2) en zet die als gewone belasting op het model. Een lineair statische berekening geeft dan de krachten "
            "in de hele brug in die stand. In die stand is de kracht in de gekozen staaf precies het maximum uit de omhullende."],
         ["brug-verkeersstanden", "brug-vervorming-verkeer-K1"]),
        ("De knopen als plaatmodel", [
            "Elke knoop is een vlak model in het vlak van het vakwerk, met tri6-membraanelementen van ongeveer 50 mm. Het model is één kant van "
            "de knoop: één knoopplaat van 16 mm en van elke staaf de plaat aan die kant. Waar een staafplaat over de knoopplaat ligt, is de "
            "dikte van het element de som van beide; de klinknagels zijn niet apart gemodelleerd, de platen werken daar als één plaat.",
            "De knoopplaat is de convexe omhullende van de aansluitingen van de staven: elke staaf begint waar hij vrij is van de onderrand en "
            "van de andere staven en overlapt de knoopplaat over 0,6 m. De staafstroken lopen door tot anderhalve staafhoogte voorbij de "
            "knoopplaat. Daar wordt het model doorgesneden; volgens Saint-Venant is de spanning daar weer die van een staaf."],
         ["knoop-K1-net", "knoop-K2-net"]),
        ("Hoe het plaatmodel wordt aangedreven", [
            "De eenvoudigste aansturing geeft alle snedeknopen de verplaatsingen van het staafmodel. Dat werkt hier niet goed: de knoopplaat is "
            "veel stijver dan de staafeinden in het staafmodel, waar de knoop een punt is. Met alle sneden op verplaatsingen trekt het plaatmodel "
            "1,3 tot 2,2 keer de staafkrachten naar zich toe.",
            "Daarom krijgt alleen de snede van de linker onderrand de verplaatsingen (dat houdt het model op zijn plaats), en krijgen de andere "
            "sneden de snedekrachten van de staven op die plaats: normaalkracht, dwarskracht en moment, verdeeld over de knopen van de snede "
            "zoals in een vlakke doorsnede. Omdat het plaatmodel één van de twee platen is, is de factor 0,5 (<i>force_factor</i>).",
            "De dwarsdrager en het windverband eindigen in de knoop, maar zitten niet in het plaatmodel. Hun krachten op de knoop komen uit het "
            "staafmodel en staan als belasting op de knopen rond het knooppunt (<i>loads</i>, ook met factor 0,5). Het eigen gewicht van de "
            "platen staat in het plaatmodel zelf.",
            "Elk plaatmodel heeft twee belastingsgevallen: permanent (aangedreven door het geval met eigen gewicht en dek) en verkeer "
            "(aangedreven door de maatgevende verkeersstand van die knoop)."]),
        ("Wat eruit komt", [
            "De figuren tonen de Von Mises-spanning in het membraan voor permanent plus verkeer. Halverwege elke staafstrook is de spanning "
            "nagenoeg vlak: daar is de normaalkracht van de strook (maal twee) gelijk aan de staafkracht uit het staafmodel, binnen 2 % van de "
            "grootste staafkracht. Dat is de controle dat de aansturing klopt. In de knoopplaat lopen de krachten van de diagonaal via de plaat "
            "naar de onderrand; de hoogste spanning buiten de sneden zit bij de hoek waar de diagonaal op de knoopplaat aansluit.",
            "Die spanning is het resultaat waarvoor het plaatmodel bestaat: het staafmodel geeft voor de diagonaal een gemiddelde spanning "
            "N/A, het plaatmodel laat zien hoeveel hoger de spanning bij de aansluiting is."],
         ["knoop-K1-spanning", "knoop-K2-spanning"]),
        ("Zelf variëren", [
            "In <font face='Courier'>benchmarks/truss_bridge.py</font> zijn de maten bovenaan aan te passen: de veldlengte, de hoogte, de "
            "plaatmaten van de staven en de dikte van de knoopplaat. <font face='Courier'>truss_bridge(h_mesh=0.025)</font> maakt het net van de "
            "knopen twee keer zo fijn; <font face='Courier'>JOINTS</font> bepaalt welke knopen als plaat worden uitgewerkt en voor welke staaf de "
            "verkeersstand wordt gezocht. Een volgende stap is de klinknagels als veren tussen staafplaat en knoopplaat (zoals in het voorbeeld "
            "met de lijfplaatstuik), zodat de verdeling over de klinknagelrijen zichtbaar wordt."]),
        ("Wat dit voorbeeld niet laat zien", [
            "Het plaatmodel is een membraan: buiging uit het vlak van de knoopplaat (bijvoorbeeld door de dwarsdrager) zit er niet in. De "
            "berekening is lineair elastisch. De vergelijking van de verkeerskracht in de diagonaal met de handberekening is geen strikte "
            "validatie: de hand verdeelt dwars met de hefboomregel en rekent met scharnierende knopen, het model met de dwarsdragers en stijve "
            "knopen. Het verschil is 5 %."]),
    ],
    "line_rocker": [
        ("Wat een lijntaats doet", [
            "Een lijntaats (of rocker) is een oplegging waarbij een cilindrisch gebogen bovendeel op een vlakke plaat staat. De verticale last "
            "gaat door een smalle strook contact; de brug kan draaien doordat het bovendeel over de plaat rolt; een horizontale kracht wordt door "
            "wrijving opgenomen tot die op is, en daarna door een aanslag. Het contact is klein en de druk is hoog: de contactdruk en de spanning "
            "onder het oppervlak bepalen de afmetingen.",
            "Dit voorbeeld rekent een plak van 1 mm dik uit een lijntaats met R = 600 mm onder 6250 kN per meter (2500 kN over 400 mm), met "
            "wrijving μ = 0,2 en een aanslag op 1 mm. Alles is volume-elementen met vlakcontact; de uitkomsten worden vergeleken met de klassieke "
            "contacttheorie."]),
        ("Het model", [
            "Het bovendeel en de onderplaat zijn hex8-elementen. De plak is in de dikterichting vastgehouden (vlakke rek). Rond het contact zijn "
            "de elementen 0,8 mm breed; verder weg groeien ze. Het onderste vlak van het bovendeel is het slave-vlak van een contact met de "
            "bovenkant van de onderplaat (Coulomb-wrijving 0,2); de zijkant van het bovendeel heeft een tweede contact met de aanslag (zonder "
            "wrijving).",
            "De last komt op een masterknoop midden boven het bovendeel. Die is star gekoppeld aan alle knopen van de bovenkant, zodat de "
            "bovenkant als een stijve bovenbouw meebeweegt, zoals onder een brugligger."],
         ["lijntaats-model"]),
        ("De belastingsgeschiedenis", [
            "Wrijving hangt af van wat er eerder is gebeurd. De taak is daarom een niet-lineaire berekening met <i>sequence</i>: de vier gevallen "
            "zijn stappen van één geschiedenis, en elk geval begint waar het vorige eindigde. Een geval bevat de totale belasting op dat moment.",
            "Stap 1: V. Stap 2: V en H = 0,1 V. Stap 3: V en H = 0,3 V. Stap 4: alleen V."]),
        ("Contactdruk en spanning tegen de theorie", [
            "Voor een cilinder op een vlak van hetzelfde staal geeft Hertz een contactstrook met halve breedte b = √(4F′R/(πE*)) en een "
            "elliptische drukverdeling met piek p0 = 2F′/(πb), met F′ de kracht per meter en E* = E/(2(1−ν²)). Hier is b = 6,4 mm en "
            "p0 = 619 MPa. De rekenkern geeft 617 MPa en 6,48 mm.",
            "Onder het contact geeft McEwen (1949) de spanningen op de as. De verticale spanning is σz = −p0/√(1 + z²/b²) en volgt de rekenkern "
            "in beide lichamen. De grootste Von Mises-spanning ligt niet aan het oppervlak maar op ongeveer 0,7 b diepte. Daar begint vloeien "
            "als een oplegging overbelast wordt, en daarom wordt een rocker op de schuifspanning onder het oppervlak getoetst en niet op de druk "
            "aan het oppervlak. Die grootste Von Mises-spanning is 8 % hoger dan in de theorie: de theorie geldt voor oneindig grote lichamen, "
            "en hier zijn ze 150 en 60 mm hoog."],
         ["lijntaats-hertz", "lijntaats-vonmises"]),
        ("Kleven, schuiven en de aanslag", [
            "Bij H = 0,1 V is H kleiner dan μV: het contact blijft kleven, de wrijving neemt heel H op en het bovendeel beweegt alleen elastisch. Toch slipt de rand van het contact: daar is de druk laag en de wrijvingsgrens snel bereikt. Cattaneo (1938) gaf de breedte van de zone die kleeft: c = b·√(1 − H/μV) = 0,71 b. De rekenkern geeft 0,68 b; de knopen liggen 0,8 mm uit elkaar, dus de rand van de zone is op een halve knoopafstand bekend. "
            "Bij H = 0,3 V is de wrijving op zijn grens μV = 0,2 V. Het bovendeel schuift tot de speling van 1 mm dicht is en de aanslag neemt "
            "de rest op: 0,1 V. Als H weer weg is, blijft het bovendeel staan waar het was: de wrijving houdt het vast. Dat is het gedrag dat een "
            "belastingsgeschiedenis nodig heeft; met een berekening per geval zou het bovendeel terugveren."],
         ["lijntaats-geschiedenis"]),
        ("Rollen", [
            "Het tweede pakket draait de bovenkant van het bovendeel over 0,01 rad onder de volle last. Een cilindrisch deel rolt dan over de "
            "plaat: het contact schuift R·θ = 6 mm op, de bovenkant gaat h·θ = 1,5 mm opzij, en de last geeft een terugdraaiend moment "
            "V·(R − h)·θ. Daarvoor is een berekening met grote verplaatsingen nodig (de last moet met het vervormde bovendeel meegaan) en een "
            "contact dat meeschuift (<i>sliding: finite</i>). Het contact en de bovenkant verplaatsen zoals de starre kinematica zegt; het moment "
            "is 2,5 % lager, omdat het bovendeel zelf ook vervormt. Er is geen wrijving nodig om te rollen."],
         ["lijntaats-rollend"]),
        ("Wat dit voorbeeld niet laat zien", [
            "Het materiaal is lineair elastisch: vloeien onder het oppervlak is niet gerekend. Een echte lijntaats heeft een eindige lengte, met "
            "drukpieken aan de uiteinden van het contact; die zitten niet in een plak met vlakke rek."]),
    ],
    "roller_bearing": [
        ("Wat een roloplegging doet", [
            "Een roloplegging laat een brug in de lengte vrij bewegen: de bovenplaat rolt over een of meer rollen. Rollen zijn vaak aan de "
            "zijkanten afgeplat, zodat ze dichter bij elkaar passen; alleen het boven- en onderstuk van de cilinder hoeft rond te zijn. Met twee "
            "rollen draagt elke rol de halve last via twee lijncontacten, boven en onder."]),
        ("Het model", [
            "Twee rollen met een straal van 150 mm, afgeplat tot 120 mm breed, 140 mm hart op hart, tussen een onderplaat en een bovenplaat van "
            "50 mm. Alles is een plak van 1 mm dik met hex8-elementen, rond elk contact 0,3 mm fijn. Er zijn vier contacten met wrijving 0,2. De "
            "bovenplaat hangt aan een masterknoop die star met de bovenkant gekoppeld is: dat is de bovenbouw. Zonder die koppeling buigt de "
            "bovenplaat tussen de rollen door en krijgen de contacten niet precies de halve last."],
         ["rollen-model"]),
        ("Contactdruk tegen Hertz", [
            "Elk contact is een cilinder op een vlak met de halve last: Hertz geeft p0 = 875 MPa en b = 2,27 mm. De rekenkern geeft voor alle vier "
            "de contacten 870 MPa en 2,28 mm. De druk is hoger dan bij de lijntaats, omdat de straal vier keer kleiner is."],
         ["rollen-hertz"]),
        ("Rollen over 10 mm", [
            "In het tweede pakket schuift de bovenplaat in tien stappen 10 mm op, onder de volle last en met grote verplaatsingen. Een rol die "
            "niet slipt, rolt dan met zijn middelpunt de helft mee en draait u/(2r) = 0,033 rad. De rekenkern geeft voor beide rollen 4,996 mm "
            "en 0,0333 rad, en de horizontale kracht die nodig is om de bovenbouw te verschuiven is 0,00006 V: een roloplegging draagt geen "
            "horizontale kracht over. Met lineaire kinematica (kleine verplaatsingen) kwam daar 3 % van V uit, een fout van de linearisering: "
            "voor rollen zijn grote verplaatsingen nodig."],
         ["rollen-verschuiving"]),
        ("Wat dit voorbeeld niet laat zien", [
            "Een echte roloplegging heeft geleidingen die de rollen evenwijdig houden en een rolweerstand door onvlakheden; die zitten er niet "
            "in. Het materiaal is lineair elastisch."]),
    ],
    "spherical_pivot": [
        ("Wat een punttaats doet", [
            "Een punttaats (sferische taats) laat de brug in alle richtingen draaien: een bolvormig bovendeel ligt in een kom met een iets grotere "
            "straal. Omdat de stralen bijna gelijk zijn, is het contactvlak veel groter dan bij een bol op een vlak, en de druk lager. Een "
            "horizontale kracht wordt door wrijving opgenomen."]),
        ("Twee modellen", [
            "Een bol met R1 = 200 mm in een kom met R2 = 220 mm, beide van gehard staal, onder V = 1000 kN. Onder alleen een verticale last is het "
            "probleem rotatiesymmetrisch. Het eerste pakket is daarom een sector van 5° van volume-elementen: zo kan het net in het contact 0,5 mm "
            "fijn zijn en rekent het model in twaalf seconden. In het vlak y = 0 houden opleggingen de sector vast; in de andere snede staan "
            "Ground Springs die alleen in de omtreksrichting werken. Dat is hoe de specificatie een scheve oplegging beschrijft [N3].",
            "Een horizontale kracht maakt het probleem niet-rotatiesymmetrisch. Het tweede pakket is een half model met een symmetrievlak in de "
            "richting van H, met elementen van 3 mm: eerst V, daarna komt H = 100 kN erbij, met wrijving μ = 0,2. Een fijner half model (2 mm) "
            "vraagt meer dan 10 GB geheugen; daarom is de controle van de druk in de sector gedaan."]),
        ("Contactdruk tegen Hertz", [
            "Voor bijna passende bollen geeft Hertz een cirkelvormig contact met straal a = (3FR/4E*)^(1/3) en piek p0 = 3F/(2πa²), met de "
            "vervangende straal R = R1·R2/(R2 − R1) = 2,2 m. Hier is a = 24,3 mm en p0 = 810 MPa. De sector geeft a = 24,2 mm en p0 = 814 MPa. "
            "Hertz zelf is hier een benadering: de theorie vraagt een contactvlak dat klein is ten opzichte van de stralen, en a/R1 is ongeveer 0,12."],
         ["punttaats-hertz"]),
        ("Kleven en slippen onder een horizontale kracht", [
            "H = 0,1 V is kleiner dan μV = 0,2 V, dus de taats schuift niet. Toch slipt een deel van het contact. Cattaneo (1938) en Mindlin "
            "(1949) lieten zien dat een rond contact onder een dwarskracht in het midden kleeft en aan de rand slipt: de druk is daar laag, dus "
            "de wrijvingsgrens is daar snel bereikt. Het kleefgebied is een cirkel met straal c = a·(1 − H/μV)^(1/3) = 0,79 a. De figuur laat "
            "per contactknoop zien hoe dicht de wrijving bij de grens μ·N zit. Volgens Mindlin kleeft het contact langs H van −19 tot +19 mm. In de "
            "rekenkern kleeft het van −12 tot +21 mm: de zone is naar de voorkant opgeschoven. Daardoor is c/a = 0,68 in plaats van 0,79, en valt deze "
            "vergelijking buiten de tolerantie van een halve knoopafstand. De druk blijft daarbij symmetrisch.",
            "De oorzaak zit in de aannames van Mindlin: zijn oplossing geldt voor twee vlakke, oneindig grote lichamen, waar schuiven en indrukken "
            "elkaar niet beïnvloeden. Hier ligt een bolle bol in een holle kom met een contactvlak dat niet klein is ten opzichte van de stralen "
            "(a/R1 = 0,12). Bij de lijntaats, waar het contact heel klein is ten opzichte van de straal (a/R = 0,01), komt dezelfde rekenkern "
            "binnen 3 % uit op Cattaneo. Een eerste versie van dit model hield de bovenkant van de bol tegen draaien; dan krijgt het contact ook een "
            "moment (de bol werkt als een kolom die boven en onder vastzit) en verschuift de druk. In dit model mag de bovenkant draaien."],
         ["punttaats-slip"]),
        ("Wat dit voorbeeld niet laat zien", [
            "Een echte punttaats heeft vaak een glijlaag (PTFE of een kunststof) tussen bol en kom, met een andere wrijving en een eigen "
            "stijfheid; hier is het staal op staal. Het materiaal is lineair elastisch."]),
    ],
    "bolt_in_tapped_hole": [
        ("De vraag", [
            "Een bout M24 klasse 10.9 is ingedraaid in een tapgat in een plaat van S355, 40 mm dik, en wordt eruit getrokken tot hij bezwijkt. "
            "Breekt de bout, of scheurt de draad in de plaat uit? Bij een bout met een moer is dat geregeld doordat de moer sterk genoeg is "
            "ontworpen; bij een tapgat in een zachter materiaal hangt het af van de inschroeflengte en van de sterkte van de plaat."]),
        ("De draad en de toleranties", [
            "De draad is de metrische draad M24 x 3 (ISO 68-1) met de gebruikelijke passing 6g voor de bout en 6H voor het gat (ISO 965-2). "
            "Gekozen is de grootste speling die de toleranties nog toelaten: de bout met zijn kleinste maten, het gat met zijn grootste.",
            "Bout (6g, minimum): buitendiameter 23,577 mm, flankdiameter 21,803 mm. Gat (6H, maximum): kerndiameter 21,252 mm, flankdiameter "
            "22,316 mm; de buitendiameter van het gat is op zijn minimum 24,000 gehouden, want die raakt de bout niet. De draagdiepte, het stuk "
            "waarover de draden elkaar overlappen, is dan (23,577 − 21,252)/2 = 1,16 mm, tegen 1,62 mm bij de nominale maten. Het verschil in "
            "flankdiameter geeft een axiale speling van 0,148 mm per flank.",
            "De spoed (de schroeflijn) is weggelaten: de draad is een reeks ringvormige groeven. Dat is het gebruikelijke model van een "
            "draadverbinding; het verschil met de schroeflijn is klein voor de verdeling van de kracht. De afronding van de draadbodem is ook "
            "weggelaten."],
         ["bout-model"]),
        ("Het model", [
            "Omdat alles rotatiesymmetrisch is, is het model een sector van 5° van volume-elementen (hex8, en wedge6 langs de as), net als de "
            "punttaats. In het vlak y = 0 houden opleggingen de sector vast; in de andere snede staan Ground Springs in de omtreksrichting. Het net "
            "volgt de draad: elke knik van het profiel ligt op een knooplijn, een flank is in drie stukken verdeeld, en de laag van de draad is "
            "ongeveer 0,5 mm fijn.",
            "Tussen de draadflanken van bout en plaat zit vlakcontact met wrijving μ = 0,1. De bout ligt aan het begin met zijn dragende flanken "
            "tegen die van de plaat. De plaat steunt op een ring op zijn bovenkant (van r = 18 tot 48 mm), zoals onder een opgeklemd onderdeel. "
            "De bovenkant van de bout, 12 mm boven de plaat, wordt in stappen omhoog getrokken (verplaatsingssturing), zodat de berekening "
            "ook voorbij de grootste kracht doorgaat."]),
        ("Bezwijken", [
            "Breuk zelf (insnoering, scheurgroei) zit niet in de rekenkern. Het bezwijken is daarom gerekend als plastische instorting: beide "
            "materialen zijn elastisch en (bijna) ideaal plastisch, met de treksterkte als vloeigrens en een heel kleine versteviging van E/1000 die het rekenen stabiel houdt (die telt ongeveer 1 % op bij de grootste kracht) (bout R_m = 1040 MPa volgens ISO 898-1, plaat "
            "f_u = 470 MPa volgens EN 10025-2). De kracht waarbij de bout niet meer sterker wordt, is de bezwijkkracht. Zo zijn ook de "
            "handformules opgezet: de treksterkte van een bout is R_m op de spanningsdoorsnede A_s, en de draad scheurt uit als de afschuifspanning "
            "op de afschuifdoorsnede van de draad 0,6 R_m bereikt.",
            "Met de maten bij de grootste speling is A_s = π/4·((d2 + d3)/2)² = 344 mm², dus A_s·R_m = 358 kN (bij nominale maten 353 mm² en "
            "367 kN). De afschuifdoorsnede van de draad in de plaat op de buitendiameter van de bout is 2200 mm² over 40 mm (Alexander 1977, "
            "VDI 2230), en de plaat scheurt pas uit bij 0,6·470·2200 = 620 kN. De bout breekt dus eerst."],
         ["bout-kracht-verplaatsing", "bout-plastische-rek"]),
        ("De verdeling over de draadgangen", [
            "Zolang alles elastisch is, dragen de eerste draadgangen aan de kant waar de bout de plaat verlaat het meest. Daar is het verschil "
            "in rek tussen bout (trek) en plaat (druk tussen draad en steunring) het grootst. Dat is de bekende ongelijke verdeling van de kracht "
            "in een moer of tapgat, en de reden dat een bout bij vermoeiing in de eerste dragende draadgang breekt."],
         ["bout-draadgangen"]),
        ("Zelf variëren", [
            "In <font face='Courier'>benchmarks/bolts.py</font> staan de maten van de draad (BOLT, HOLE), de sterktes, de plaatdikte en de "
            "vrije lengte bovenaan. Met een kortere inschroeflengte of een zwakker materiaal (aluminium: f_u ongeveer 300 MPa) komt de "
            "uitscheurkracht van de plaat onder die van de bout, en verschuift het bezwijken naar de draad van de plaat. Met de nominale maten "
            "(BOLT d = 24,000, d2 = 22,051; HOLE D1 = 20,752, D2 = 22,051) is het verschil met de grootste speling te zien."]),
        ("Wat dit voorbeeld niet laat zien", [
            "Er is geen insnoering en geen breuk: het plateau is plastische instorting met de treksterkte als vloeigrens, dus de vergelijking met "
            "A_s·R_m is geen strikte validatie. Voorspanning, wringing door het aandraaien en buiging van de bout zitten er niet in. De schroeflijn "
            "is vervangen door groeven."]),
    ],
    "riveted_flange": [
        ("De vraag", [
            "Bij een geklonken stuik met meerdere rijen klinknagels draagt de eerste rij (aan de kant waar de kracht uit de plaat komt) "
            "het meest. Voor vermoeiing telt de spanning bij het gat in die rij: het aandeel van de rij maal de piekfactor van een gat met een "
            "pen. Rodenburg, Hengeveld en Maljaars (IABSE Gent 2025) hebben dat voor twee details van een bestaande brug met volumemodellen "
            "uitgezocht, met klemkracht en wrijving, en bevelen voor de praktijk een eenvoudiger model aan: platen met de klinknagels als veren. "
            "Dit voorbeeld rekent dat model voor de flenzen van beide details en vergelijkt het met hun volumemodellen."]),
        ("De flenzen", [
            "Detail 1 is een brede flens (590 mm tot de symmetrierand) van 12 mm met drie rijen klinknagels; de strips hebben verschillende "
            "diktes en een schuine rand onder het lijf. Detail 2 is een smallere flens (250 mm) met zes verspringende rijen, in een dikke "
            "(20 mm) en een dunne (6,5 mm) uitvoering. De maten komen uit figuur 10 en 12 van de paper. Omdat bij detail 2 de klinknagels "
            "verspringen, telt elke klinknagel als een eigen rij (optie B in de paper)."],
         ["flens-indeling"]),
        ("Het platenmodel", [
            "De ply en de strips (beide kanten samen) zijn membranen van quad8-elementen op een net van 10 mm dat door elke klinknagel en "
            "elke rand van een strip loopt. Op de plek van een klinknagel liggen twee knopen boven elkaar, een in de ply en een in de strip, "
            "verbonden met een spring2 met de stijfheid van Maljaars e.a. (2024): de ply, de strip en de klinknagel als veren in serie. Er "
            "zijn geen gaten: die hebben weinig invloed op de verdeling over de rijen.",
            "Uitkomst voor de eerste rij: 0,38, 0,15 en 0,18, tegen 0,35, 0,13 en 0,16 in de volumemodellen van de paper. Het platenmodel "
            "geeft dus steeds meer, 8 tot 17 %, en is daarmee een veilige schatting, zoals de paper zegt. Met een net van 5 of 20 mm verandert "
            "dat minder dan 2 %. Voor beide uitvoeringen van detail 2 ligt de afwijking (net) buiten de tolerantie van 10 %; in de tabel staat daarom ook de eenzijdige "
            "toets (niet onder het volumemodel), die wel klopt."],
         ["flens-rijkrachten"]),
        ("Het gat in de eerste rij", [
            "Tabel 5 van de paper geeft K_t,pin: de piekspanning aan de rand van het gat als de klinknagel een pen is zonder wrijving of "
            "klemkracht, gedeeld door de spanning in de netto doorsnede. Hier is alleen de ply met de eerste rij gaten gemodelleerd, met de "
            "echte breedte en randen, als membraan met een O-net om elk gat en een elastische pen die met compression_only-veren tegen de "
            "rand drukt.",
            "Detail 1 komt op 4,6 tegen 5,0 (8 % lager, zoals bij de lijven). Detail 2 komt op 9,2 tegen 11,9: 23 % lager, buiten de "
            "tolerantie. Een fijner net verandert dat niet (9,0 tot 9,2), en een volumemodel van een strip met hetzelfde gat geeft 8,1, "
            "dus het ligt niet aan de vlakspanning. Het verschil is niet verklaard; mogelijk rekent de paper de netto doorsnede bij dit gat "
            "dicht bij de vrije rand anders."],
         ["flens-gat-spanning"]),
        ("Wat dit voorbeeld niet laat zien", [
            "Klemkracht en wrijving zitten niet in deze modellen; ze verlagen in werkelijkheid het aandeel van de eerste rij en de piekspanning. "
            "Het volumemodel met klemmen en wrijving staat voor een kolom van het lijf in het voorbeeld van de geklonken stuik als volumemodel. "
            "Een volledig volumemodel van de flens met klemkracht (tabel 6 van de paper) is te zwaar voor deze rekenkern."]),
    ],
    "necking_bar": [
        ("De vraag", [
            "Kan de rekenkern taaie breuk van staal volgen: vloeien tot grote rekken, insnoeren, en het moment waarop een scheur begint? "
            "Yang, Veljkovic en Liu (TU Delft, Engineering Structures 2021) doen dat voor bouten M16 8.8 in trek met een schade-index: de "
            "plastische rek wordt opgeteld, gewogen naar de spanningstoestand (de triaxialiteit), en breuk begint waar de index 1 wordt. Dit "
            "voorbeeld laat de bouwstenen daarvan zien op een staaf, waar de uitkomst vooraf bekend is."]),
        ("Het materiaal", [
            "De verstevigingskromme komt uit figuur 5 van de paper: de technische spanning-rekkromme van de bouten, omgerekend naar ware spanning "
            "en ware rek tot de treksterkte (930 MPa bij 7 % rek), en daarna verlengd met de wet van Ling (W = 0, een machtswet die aansluit op "
            "de treksterkte). In het pakket staat de kromme als hardening_curve in de uitbreiding osmf_solver van het Material, met "
            "finite_strain (grote rekken, in logaritmische rek) en fracture (het criterium en zijn parameters)."]),
        ("Eén element tot een ware rek van 1", [
            "Eén hex8 wordt uitgerekt tot een logaritmische rek van 1 (de lengte maal 2,7). In zo'n homogene staaf is alles exact bekend: de "
            "plastische rek, de spanning, de kracht op de versmalde doorsnede, de triaxialiteit 1/3 en de schade-index. De rekenkern volgt die tot "
            "op 10<super>-6</super>, voor Rice-Tracey en voor Bao-Wierzbicki, en de grootste kracht ligt op het punt van Considère."]),
        ("Een staaf die insnoert", [
            "Een ronde staaf van 12 mm met de halve lengte van 30 mm, als sector van 5° van volume-elementen, met in het symmetrievlak een 1 % "
            "kleinere straal zodat de insnoering daar begint. De staaf wordt met opgelegde verplaatsingen in stappen tot 4 mm getrokken. Zolang "
            "hij gelijkmatig rekt is de kracht de technische spanning maal de oorspronkelijke doorsnede: het maximum is 930 MPa maal 113,1 mm<super>2</super> "
            "= 105,2 kN bij 2,1 mm. De rekenkern geeft 104,6 kN bij 2,1 mm. Daarna snoert de staaf in, daalt de kracht en loopt de rek in de "
            "insnoering op.",
            "Voor grote rekken gebruikt de rekenkern het F-bar-element (de volumeverandering van het midden van het element in elk "
            "integratiepunt). Zonder F-bar blokkeert een hex8 bij plastisch vloeien (het volume moet gelijk blijven): de staaf bereikt dan wel "
            "dezelfde grootste kracht, maar snoert nauwelijks in; bij 4 mm is de kracht 100 kN in plaats van 85 kN. Met hex20 en "
            "gereduceerde integratie (2 × 2 × 2 punten) op een net met de halve dichtheid is de grootste kracht 104,7 kN en bij 4 mm "
            "83,8 kN: dezelfde insnoering, in minder dan de helft van de rekentijd."],
         ["staaf-kracht", "staaf-insnoering"]),
        ("De bout", [
            "Het model van de bout (bolt_hex20 in <font face='Courier'>benchmarks/fracture.py</font>) is een sector van 5° met de draad "
            "zoals gemeten (buiten- en kerndiameter uit figuur 3 van de paper), de uitloop van de draad over twee spoed en 12 mm schacht. "
            "De moer is star: de dragende flanken van de bout steunen op een elastische ondergrond langs de normaal van de flank (E per mm), "
            "zonder wrijving. De rest van de schacht en de proefopstelling (60 kN/mm, paper §2.1) zijn bij de verplaatsing opgeteld.",
            "Eerst is dit met hex8 en F-bar geprobeerd, zoals de staaf. In de bout werd de stijfheidsmatrix bijna singulier zodra de vrije "
            "draad vloeide, en zonder F-bar blokkeert de hex8 en snoert hij niet in. Met kwadratische elementen, hex20 met 2 × 2 × 2 "
            "integratiepunten (zoals de paper ook kwadratische elementen gebruikt), rekent de bout stabiel door tot ver na de insnoering.",
            "De paper zegt dat de breuk bij Tension130 en Tension141 in de kern van de insnoering begint. Hier is daarom de schade-index in de "
            "kern de maat voor het begin van de breuk. Aan het oppervlak van de draadbodem loopt de index eerder op: de vlakke bodem van "
            "dit model sluit met een scherpe hoek op de flank aan, waar de echte (gerolde) draad een afronding heeft.",
            "Tension130: grootste kracht 145,4 kN tegen 149,1 kN in de proef (−2,5 %) en 147,2 kN in de paper. De kern bereikt D = 1 bij "
            "7,1 mm (Rice-Tracey) en 7,0 mm (Bao-Wierzbicki), tegen 8,5 en 8,3 mm in de paper en 8,6 mm in de proef: 16 % eerder, net buiten "
            "de vooraf gekozen marge van 15 %. De breuk begint in de kern van de vrije draad, zoals in de paper. Een deel van het verschil zit in de "
            "starre moer: in de paper vloeit de draad van de moer mee (sterkte 0,8 maal die van de bout), wat verplaatsing toevoegt.",
            "Tension141 (28 mm vrije draad): grootste kracht 143,7 kN tegen 147,3 kN in de proef (−2,4 %) en 146,0 kN in de paper. De kern "
            "bereikt D = 1 bij 8,4 mm (Rice-Tracey) en 8,1 mm (Bao-Wierzbicki), tegen 9,6 en 9,4 mm in de paper en 9,5 mm in de proef: "
            "12 tot 14 % eerder, binnen de marge. Ook hier begint de breuk in de kern van de vrije draad. In beide proeven komt de "
            "langere vrije draad terug als een grotere bezwijkverplaatsing, zoals in tabel 1.",
            "De proeven 118 en 122 bezweken door uitscheuren van de draad; dat kan met een starre moer niet en is niet gerekend."],
         ["bout-130-kracht-schade", "bout-130-schade", "bout-141-kracht-schade", "bout-141-schade"]),
        ("Wat dit voorbeeld niet laat zien", [
            "Elementen worden niet verwijderd: de berekening loopt door voorbij D = 1, en het begin van de breuk is het moment waarop D ergens 1 "
            "wordt. Na de insnoering hangt de schade-index af van de grootte van de elementen."]),
    ],
}
