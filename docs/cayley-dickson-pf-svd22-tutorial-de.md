# Cayley-Dickson-PF-SVD für Einsteiger

**Vom Drehen einer komplexen Zahl bis zur Zerlegung einer 2×2-Matrix über
Sedenionen und beliebig hohen Cayley-Dickson-Algebren.**

Vorausgesetzt werden reelle Zahlen, die euklidische Länge eines
Vektors, gewöhnliche Matrixmultiplikation und etwas Trigonometrie.
Quaternionen, Oktonionen und Sedenionen werden dort erklärt, wo wir sie
brauchen.

Wer zuerst das Ergebnis sehen möchte, liest Abschnitt 8 (durchgerechnete
Matrix) und Abschnitt 11 (Rust-Beispiel). Wer nur den Algorithmus verstehen
möchte, kann die mathematischen Beweise in den Abschnitten 4 und 5 zunächst
überspringen.
Die [kompakte formale Herleitung auf Englisch](cayley-dickson-pf-svd22.md)
verwendet dieselbe Konvention wie diese Anleitung.

## In fünf Minuten: die Idee

1. **Eine Zahl reell machen.** Bei komplexen Zahlen klappt das durch eine
   einzelne Drehphase, bei Sedenionen im Allgemeinen nicht. Dort sind
   nur bestimmte Phasen garantiert längenerhaltend.
2. **Vier Koordinaten auswählen.** Mit drei Basismultiplikationen können
   wir gezielt vier Vorzeichen wechseln. Zwei solcher Vorzeichenfilter
   kombinieren wir so, dass sich Drehungen auf allen anderen Koordinaten
   gegenseitig aufheben.
3. **Vier Koordinaten auf eine reduzieren.** Die ausgewählte Vierergruppe
   ist eine Quaternion. Wir drehen ihren Vektor zur reellen Achse und
   wiederholen das für alle Gruppen. Bereits eliminierte Komponenten
   bleiben null. Eine beliebig große Zahl wird dadurch reell.
4. **Dasselbe auf die Matrix anwenden.** Zwei Linksphasenfolgen machen
   die erste Spalte reell; eine reelle Givens-Rotation erzeugt unten
   links eine Null; eine Rechts- und eine Linksphasenfolge machen
   die restlichen Einträge reell.
5. **Kleine reelle SVD.** Die verbleibende reelle 2×2-Matrix zerlegen wir
   wie gewohnt. Für die vollständige Rückrechnung speichern wir alle
   Phasen und wenden deren Inversen in umgekehrter Reihenfolge an.

Damit erhält man die PF-SVD für alle Dimensionen 1, 2, 4, 8, 16, 32, …
Da jede lokale Quaternionenoperation nur vier Komponenten berührt, sind
kompakte Rechnung und Speicherung linear in der Dimension. Die
zwei Diagonalwerte sind nicht allgemein die gewöhnlichen Singulärwerte
des zugehörigen großen reellen Operators.

## Inhaltsverzeichnis

1. [Was wollen wir erreichen?](#1-was-wollen-wir-erreichen)
2. [Was ist eine Cayley-Dickson-Zahl?](#2-was-ist-eine-cayley-dickson-zahl)
3. [Die Grundidee: eine Zahl auf die reelle Achse drehen](#3-die-grundidee-eine-zahl-auf-die-reelle-achse-drehen)
4. [Welche Multiplikationen bleiben sichere Drehungen?](#4-welche-multiplikationen-bleiben-sichere-drehungen)
5. [Der entscheidende Trick: vier Koordinaten isolieren](#5-der-entscheidende-trick-vier-koordinaten-isolieren)
6. [Eine beliebig große Zahl normalisieren](#6-eine-beliebig-große-zahl-normalisieren)
7. [Von der Zahl zur 2×2-Matrix](#7-von-der-zahl-zur-22-matrix)
8. [Ein komplett durchgerechnetes Sedenionenbeispiel](#8-ein-komplett-durchgerechnetes-sedenionenbeispiel)
9. [Was sind die zwei PF-Werte?](#9-was-sind-die-zwei-pf-werte)
10. [Faktoranzahl und Aufwand](#10-faktoranzahl-und-aufwand)
11. [Vom Beweis zum Rust-Code](#11-vom-beweis-zum-rust-code)
12. [Grenzen und offene Fragen](#12-grenzen-und-offene-fragen)

## 1. Was wollen wir erreichen?

Bei der klassischen reellen Singulärwertzerlegung gilt

$$
A = U\Sigma V^T,\qquad
\Sigma = \operatorname{diag}(\sigma_1,\sigma_2),
\quad \sigma_1\geq\sigma_2\geq0.
$$

Die Matrizen $U$ und $V$ sind orthogonal: Ihre Multiplikation verändert
die euklidische Länge eines Vektors nicht.

Wir suchen etwas Ähnliches für

$$
A=\begin{pmatrix}a&b\\c&d\end{pmatrix},
$$

wobei jeder der vier Einträge selbst eine hyperkomplexe Zahl mit $N$
reellen Komponenten ist. Die gesamte Matrix enthält also $4N$ reelle
Zahlen.

Unser Ziel ist, die Einträge durch **längenerhaltende
Cayley-Dickson-Skalarmultiplikationen** und gewöhnliche reelle
Zeilen-/Spaltenrotationen so zu transformieren, dass am Schluss nur zwei
nichtnegative reelle Zahlen auf der Diagonale stehen.

Wir nennen diese Konstruktion **Phase-Factored SVD (PF-SVD)**.
Eine Phase ist hier ein hyperkomplexer Faktor, dessen Multiplikation als
reeller linearer Operator orthogonal ist. Eine Phasenfolge ist eine
geordnete Folge solcher Multiplikationen.

Zwei Dinge sind wichtig:

- Wir erhalten eine umkehrbare Diagonalisierung in der
  $4N$-dimensionalen Welt der Matrixkoeffizienten.
- Wir behaupten **nicht**, dass die beiden Zahlen die gewöhnlichen
  Singulärwerte einer reellen $2N\times2N$-Operatormatrix sind.
  Der Unterschied wird in Abschnitt 9 erklärt.

Die zentrale Frage ist: Funktioniert dies auch dann noch, wenn die
hyperkomplexe Algebra nicht mehr assoziativ ist und sogar Nullteiler hat?

Die Antwort für diese PF-SVD ist ja, für jede Dimension $N=2^n$.

## 2. Was ist eine Cayley-Dickson-Zahl?

### 2.1 Immer wieder verdoppeln

Man fängt mit den reellen Zahlen an und verdoppelt deren Anzahl an
Komponenten. Wir nennen die entsprechende Algebra der Dimension $N$
im Folgenden $A_N$:

| Algebra | Dimension $N$ | Darstellung |
|---|---:|---|
| Reell | 1 | $x_0$ |
| Komplex | 2 | $x_0+x_1e_1$ |
| Quaternionen | 4 | $x_0+\cdots+x_3e_3$ |
| Oktonionen | 8 | $x_0+\cdots+x_7e_7$ |
| Sedenionen | 16 | $x_0+\cdots+x_{15}e_{15}$ |
| Nächste Verdopplungen | 32, 64, 128, … | $x_0+\cdots+x_{N-1}e_{N-1}$ |

Die Symbole $e_i$ heißen Basiselemente. $e_0=1$ ist das reelle
Einheitselement. Für jedes andere Basiselement gilt $e_i^2=-1$.

Man kann sich die Zahl zunächst einfach als Vektor vorstellen:

$$
x=(x_0,x_1,\ldots,x_{N-1}).
$$

Ihre Konjugierte und ihre euklidische Länge sind

$$
\bar x=(x_0,-x_1,\ldots,-x_{N-1}),\qquad
|x|=\sqrt{\sum_{i=0}^{N-1}x_i^2}.
$$

Zum Beispiel hat $3e_1+4e_7$ die Länge $5$, unabhängig davon,
in welche größere Cayley-Dickson-Algebra wir es einbetten.

### 2.2 Wie multipliziert man?

Eine Zahl in Dimension $N=2h$ besteht aus einem Paar von Zahlen
in Dimension $h$:

$$
x=(a,b),\quad y=(c,d).
$$

Die in dieser Bibliothek benutzte Multiplikationsregel lautet

$$
(a,b)(c,d)=(ac-\bar d b,\; da+b\bar c).
$$

Auch die Reihenfolge der Teilprodukte ist wichtig. Konjugation ist

$$
\overline{(a,b)}=(\bar a,-b).
$$

Die Multiplikation wird bis zu reellen Zahlen rekursiv heruntergebrochen.
Für reelle $a,b,c,d$ ergibt das gerade die vertraute komplexe
Multiplikation $(ac-bd,ad+bc)$.

Die Basiselemente der verdoppelten Algebra sind

$$
e_i=(e_i,0),\quad e_{h+i}=(0,e_i),\quad 0\leq i<h,
$$

wobei rechts die Basiselemente der kleineren Algebra stehen.
Zum Beispiel ist $e_h=(0,1)$.

### 2.3 XOR: die Indizes bestimmen das Produkt

Jedes Produkt zweier Basiselemente ist wieder ein Basiselement mit einem
Vorzeichen:

$$
e_i e_j=\varepsilon_N(i,j)e_{i\mathbin{\mathrm{xor}}j},
\qquad\varepsilon_N(i,j)\in\{+1,-1\}.
$$

XOR ist das bitweise exklusive Oder. Zum Beispiel gilt
$3\mathbin{\mathrm{xor}}5=6$, weil binär $011\mathbin{\mathrm{xor}}101=110$.
Also ist $e_3e_5$ entweder $e_6$ oder $-e_6$. Die
Cayley-Dickson-Regel entscheidet über das Vorzeichen.

Wer das exakt berechnen möchte, erhält aus der Paarregel für $N=2h$
folgende vier Fälle (die Vorzeichenfunktion in Dimension 1 ist immer 1):

| Indizes | Vorzeichen in Dimension $N$ |
|---|---|
| $i<h,\ j<h$ | $\varepsilon_h(i,j)$ |
| $i<h,\ j\geq h$ | $\varepsilon_h(j-h,i)$ |
| $i\geq h,\ j<h$ | $\varepsilon_h(i-h,j)$ für $j=0$, sonst dessen Negatives |
| $i\geq h,\ j\geq h$ | $-\varepsilon_h(j-h,i-h)$ für $j=h$, sonst $\varepsilon_h(j-h,i-h)$ |

Das ist die Rekursion, die im Code `basis_sign()` implementiert.
Sie benötigt keine gespeicherten Multiplikationstabellen.

Drei nützliche Identitäten folgen ebenfalls aus der Paarregel.
Hier ist der kurze Induktionsbeweis, damit wir sie später benutzen
dürfen, ohne Assoziativität anzunehmen.

**Konjugation kehrt Produktreihenfolgen um.** In Dimension 1 ist das
trivial. Unter der Annahme der Identität für die kleinere Algebra
erhalten wir für $x=(a,b)$ und $y=(c,d)$

$$
\overline{xy}=(\bar c\bar a-\bar b d,-da-b\bar c)
=(\bar c,-d)(\bar a,-b)=\bar y\bar x.
$$

**Produkt mit der Konjugierten.** Unter der entsprechenden
Induktionsannahme liefert die Paarformel

$$
(a,b)(\bar a,-b)=(a\bar a+\bar b b,-ba+ba)
=(|a|^2+|b|^2,0).
$$

Für die umgekehrte Reihenfolge folgt analog
$\bar x x=x\bar x=|x|^2e_0$. Dies ist keine Behauptung über
die Norm eines beliebigen Produkts!

**Imaginäre Basiselemente.** Aus $\bar e_i=-e_i$ für $i>0$ folgt
$e_i^2=-1$. Für unterschiedliche imaginäre Basiselemente ist
$u=e_i+e_j$ ebenfalls rein imaginär, und $u^2=-|u|^2=-2$.
Durch bilineares Ausmultiplizieren folgt
$-1-1+e_ie_j+e_je_i=-2$, also $e_ie_j=-e_je_i$.
Auch dafür mussten wir keine Klammern verschieben.

### 2.4 Warum wird es ab Dimension 16 schwierig?

| Eigenschaft | Reell / komplex | Quaternionen | Oktonionen | Sedenionen und höher |
|---|---|---|---|---|
| Kommutativ | Ja | Nein | Nein | Nein |
| Assoziativ | Ja | Ja | Nein | Nein |
| Alternativ | Ja | Ja | Ja | Nein |
| Norm multiplikativ | Ja | Ja | Ja | Nein |
| Nullteiler möglich | Nein | Nein | Nein | Ja |

Assoziativ heißt beispielsweise $(xy)z=x(yz)$, alternativ bedeutet
unter anderem $x(xy)=(xx)y$ und $(yx)x=y(xx)$.

In allen Dimensionen gilt zwar

$$
\bar x x = x\bar x=|x|^2\,1.
$$

Ab den Sedenionen kann man daraus aber nicht mehr folgern, dass
Multiplikation mit $x/|x|$ alle Längen erhält oder dass man eine
beliebige Multiplikation einfach durch Konjugation des Faktors
rückgängig macht. Ohne Assoziativität darf man Klammern nicht
verschieben. Genau dieses Problem umgehen wir.

## 3. Die Grundidee: eine Zahl auf die reelle Achse drehen

### 3.1 Zwei Dimensionen

Die komplexe Zahl $z=3+4i$ hat Länge 5. Wir multiplizieren mit

$$
p=\frac{3-4i}{5}.
$$

Dann gilt $|p|=1$ und

$$
pz=\frac{(3-4i)(3+4i)}5=\frac{9+16}5=5.
$$

Wir haben $z$ durch eine Drehung auf die positive reelle Achse gebracht:

```text
Imaginär
    ^
  4 |       • z = 3 + 4i
    |      /
    |     / Länge 5
    |    /
  0 +---+----•----------> Reell
        3    5
           p*z = 5
```

Der Winkel von $z$ ist $\operatorname{atan2}(4,3)$. Multiplikation mit
$p$ dreht um den negativen Winkel. Sie erhält nicht nur die Länge
von $z$, sondern auch die Länge jeder anderen komplexen Zahl.

### 3.2 Bis zu acht Dimensionen

Bei reellen, komplexen, quaternionischen und oktonionischen Zahlen
gilt die komponierende Norm $|xy|=|x||y|$. Hier kann man bei $x\ne0$
genau wie eben die Phase

$$
p=\bar x/|x|
$$

verwenden. Sie bringt $x$ auf die positive reelle Achse,
erhält jede Länge und ihre Multiplikation wird durch die
konjugierte Phase rückgängig gemacht.

Bei Oktonionen ist die letzte Aussage trotz fehlender Assoziativität
zulässig: Normkomposition macht $L_p$ orthogonal; seine Adjungierte
ist $L_{\bar p}$ (dies folgt z. B. aus den schiefsymmetrischen
imaginären Basisaktionen des nächsten Abschnitts). Orthogonalität
bedeutet, dass die Adjungierte die inverse Abbildung ist.

### 3.3 Ab den Sedenionen

Auch dort würde $\bar x/|x|$ den speziellen Vektor $x$ auf $|x|$ bringen.
Wir brauchen aber mehr: Dieselbe Phase muss etwa den *anderen*
Eintrag in einer Matrixzeile ebenfalls längenerhaltend transformieren.

Eine beliebige Einheitssedenionenzahl kann das nicht garantieren.

Wir ersetzen daher die einzelne Phase durch eine Folge besonders
einfacher Phasen, von denen wir beweisen können, dass sie jeweils
alle Längen erhalten. Das ist der Kern der allgemeinen Lösung.

## 4. Welche Multiplikationen bleiben sichere Drehungen?

In diesem Abschnitt betrachten wir **Abbildungen**. Das löst das Problem
mit den Klammern.

### 4.1 Multiplikation als linearer Operator

Für ein Basiselement $e_i$ schreiben wir

$$
L_i(x)=e_i x,\qquad \mathcal R_i(x)=x e_i.
$$

$L_i$ und $\mathcal R_i$ sind gewöhnliche reelle lineare Abbildungen
auf den $N$ reellen Komponenten von $x$. Sie vertauschen die Komponenten
und wechseln gegebenenfalls ihr Vorzeichen. Denn
$e_i e_j=\pm e_{i\mathbin{\mathrm{xor}}j}$.

Eine solche **vorzeichenbehaftete Permutation** verändert keine Länge.
Insbesondere ist $L_i$ eine orthogonale reelle $N\times N$-Matrix.

**Wichtig:** Das Produkt $L_iL_j$ bedeutet

$$
L_iL_j(x)=e_i(e_jx).
$$

Das ist nicht allgemein dasselbe wie $(e_ie_j)x$.
Operatoren sind als Funktionen stets assoziativ komponierbar;
die Cayley-Dickson-Skalare selbst im Allgemeinen nicht.

### 4.2 Zweimal mit derselben imaginären Basis multiplizieren

Für alle $i>0$ gilt nicht nur $e_i^2=-1$, sondern die stärkere Aussage

$$
L_i^2=-I,\qquad \mathcal R_i^2=-I.
$$

Hier bezeichnet $I$ die Identitätsabbildung, also $I(x)=x$.
Diese Aussage gilt für die einzelnen imaginären Basiselemente in
**jeder Cayley-Dickson-Dimension**, nicht für beliebige imaginäre
Linearkombinationen.

**Beweis durch Verdopplung:** Wir nehmen an, dass die Aussage in
Dimension $h$ stimmt, und untersuchen Dimension $2h$.

Ein Basiselement der unteren Hälfte ist $(u,0)$ mit imaginärem
Basiselement $u$. Nach der Paarformel folgt

$$
L_{(u,0)}(a,b)=(ua,bu).
$$

Zweimal angewandt ergibt das $(u(ua),(bu)u)=(-a,-b)$,
wegen der beiden Induktionsannahmen.

Für ein Basiselement der oberen Hälfte $(0,u)$,
wobei $u$ auch $1$ sein darf, gilt

$$
L_{(0,u)}(a,b)=(-\bar b u,u\bar a).
$$

Noch einmal dieselbe Multiplikation liefert

$$
\begin{aligned}
L_{(0,u)}^2(a,b)
 &=(-\overline{u\bar a}\,u,\;u\overline{-\bar b u})\\
 &=(-(a\bar u)u,\;-u(\bar u b))\\
 &=(-a,-b).
\end{aligned}
$$

In der letzten Zeile wurde nur die inverse Wirkung der unteren
Basis benutzt: Für $u=1$ ist sie trivial, sonst $\bar u=-u$ und
die Induktionsannahme liefert die beiden Identitäten.
Das Argument beginnt in der reellen Algebra, in der es für imaginäre
Basiselemente nichts zu zeigen gibt.

Rechtsmultiplikation folgt durch Konjugation aus Linksmultiplikation:
$\overline{u\bar x}=x\bar u$. Damit ist der Induktionsschritt
für beide Seiten abgeschlossen.

### 4.3 Aus zwei sicheren Operationen wird eine Drehung

Weil $L_i$ orthogonal ist, gilt $L_i^T=L_i^{-1}$.
Aus $L_i^2=-I$ folgt $L_i^{-1}=-L_i$.
Eine **schiefsymmetrische** Matrix erfüllt genau $L_i^T=-L_i$.

Wir bauen nun eine Phase

$$
p_i(\theta)=\cos\theta+e_i\sin\theta.
$$

Linksmultiplikation mit dieser Phase hat den Operator

$$
B_i(\theta)=\cos\theta\,I+\sin\theta\,L_i.
$$

Warum ist dieser orthogonal? Mit $c=\cos\theta$, $s=\sin\theta$:

$$
\begin{aligned}
B_i(\theta)^TB_i(\theta)
 &=(cI-sL_i)(cI+sL_i)\\
 &=c^2I-s^2L_i^2\\
 &=(c^2+s^2)I=I.
\end{aligned}
$$

Damit ist die Längenerhaltung bewiesen, ohne irgendeine allgemeine
Normmultiplikativität zu verlangen. Die inverse Phase ist
$B_i(-\theta)$ bzw. $\bar p_i(\theta)$.

$x=p_i(\theta)y$ ist also für jede Dimension eine sichere
Skalarmultiplikation, und die konjugierte rechte Aktion ist ebenso sicher.

Wir können auch $B_i(\theta)=\exp(\theta L_i)$ schreiben.
Das ist lediglich die bekannte Taylorreihen-Identität, da
$L_i^2=-I$; man muss keine Matrixexponentialfunktion berechnen.

### 4.4 Was rotiert eine solche Phase?

$L_i$ verbindet jede Koordinate $j$ mit $j\mathbin{\mathrm{xor}}i$.
Zum Beispiel bildet $L_1$ in Dimension 16 die Paare

```text
(0,1) (2,3) (4,5) (6,7)
(8,9) (10,11) (12,13) (14,15)
```

und innerhalb jedes Paares wirkt $B_1(\theta)$ als zweidimensionale
Drehung (je nach Vorzeichenkonvention im einen oder anderen Drehsinn).

Das ist nützlich, aber noch nicht genug: Alle acht Paare drehen sich
gleichzeitig. Um gezielt Komponenten zu eliminieren, möchten wir nur
einige der Paare drehen und alle übrigen in Ruhe lassen.

## 5. Der entscheidende Trick: vier Koordinaten isolieren

Dies ist der mathematische Kern. Es lohnt sich, zuerst das konkrete
Sedenionenbild zu betrachten. Danach erklären wir, warum es für
jede weitere Verdopplung genauso funktioniert.

### 5.1 Vierergruppen

Für $N=2h$ bilden wir für jedes $1\leq k<h$ die Gruppe

$$
Q_k=\{0,k,h,h+k\}.
$$

In Dimension 16 ist $h=8$:

| $k$ | Gruppe $Q_k$ |
|---:|---|
| 1 | 0, 1, 8, 9 |
| 2 | 0, 2, 8, 10 |
| 3 | 0, 3, 8, 11 |
| 4 | 0, 4, 8, 12 |
| 5 | 0, 5, 8, 13 |
| 6 | 0, 6, 8, 14 |
| 7 | 0, 7, 8, 15 |

Alle Gruppen teilen sich die Koordinaten 0 und 8.
Die übrigen Koordinaten kommen jeweils in genau einer Gruppe vor.

Unser Ziel: Innerhalb einer solchen Gruppe wie mit einer
Quaternion rechnen, außerhalb der Gruppe aber **überhaupt nichts
verändern**.

### 5.2 Ein gezielter Vorzeichenwechsel aus drei Multiplikationen

Wir definieren den Operator

$$
D_i=L_iL_hL_{h+i},\qquad 1\leq i<h.
$$

Dieser Operator bedeutet: erst mit $e_{h+i}$, dann mit $e_h$ und zum
Schluss mit $e_i$ von links multiplizieren. Er besteht damit aus
drei erlaubten isometrischen Phasen.

Was dabei herauskommt, ist erstaunlich einfach:

> $D_i$ ändert ausschließlich die vier Vorzeichen in $Q_i$.
> Alle anderen Koordinaten bleiben unverändert.

Für Sedenionen etwa:

```text
Index:   0  1  2  3  4  5  6  7 │ 8  9 10 11 12 13 14 15
D_2:     -  +  -  +  +  +  +  + │ -  +  -  +  +  +  +  +
D_4:     -  +  +  +  -  +  +  + │ -  +  +  +  -  +  +  +
```

`-` bedeutet, dass die entsprechende Koordinate negiert wird,
`+` bedeutet keine Veränderung. Beide Operationen sind ihre eigene
Inverse: $D_i^2=I$. Verschiedene $D_i$ kommutieren, da sie nur
Vorzeichen wechseln.

### 5.3 Warum gilt der Vorzeichenwechsel?

Das ist keine zufällige Eigenschaft einer 16-dimensionalen
Multiplikationstabelle.

Schreiben wir $x=(a,b)$ mit $a,b\in A_h$ und $u=e_i\in A_h$.
Die drei Multiplikationen sind:

$$
\begin{aligned}
L_{h+i}(a,b)&=(-\bar b u,u\bar a),\\
L_hL_{h+i}(a,b)&=(au,ub),\\
D_i(a,b)&=(u(au),(ub)u).
\end{aligned}
$$

Für eine beliebige untere Basiskoordinate $v=e_j$
prüfen wir nun $u(vu)$ und $(uv)u$:

- $v=1$: beide Ausdrücke sind $u^2=-1$.
- $v=u$: beide Ausdrücke sind $-u$.
- $v$ anderes imaginäres Basiselement: $vu=-uv$ und
  $u(uv)=-v$, also $u(vu)=v$. Mit der rechten Basisquadratregel
  folgt ebenso $(uv)u=v$.

Wegen Linearität sind in jeder Hälfte genau die Komponenten 0 und $i$
negiert. Zusammen sind das die vier in $Q_i$.
Somit gilt die Aussage in jeder Verdopplungsstufe.

### 5.4 Die gewünschte Drehung aus vier gewöhnlichen Drehungen

Nehmen wir $N=16$, $h=8$ und möchten die Gruppe $Q_1=\{0,1,8,9\}$
isolieren. Dazu wählen wir die beiden Vorzeichenwechsel $D_2$ und $D_4$.

Zunächst betrachten wir $X=L_1$. Was macht die Zusammensetzung
$D_2XD_2$? Sie wechselt vor einer Drehaktion einige Vorzeichen und
danach dieselben Vorzeichen erneut.

In einem Koordinatenpaar gilt:

- Wenn beide Endpunkte oder keiner der Endpunkte negiert werden,
  bleibt die Wirkung von $X$ gleich.
- Wenn genau ein Endpunkt negiert wird, kehrt sich das Vorzeichen
  von $X$ auf dem ganzen Paar um.

**Beispiel:** Sei $D=\operatorname{diag}(-1,+1)$ und
$X=\begin{pmatrix}0&-1\\1&0\end{pmatrix}$.
Dann ist durch gewöhnliches Ausmultiplizieren $DXD=-X$.

Da $X=L_1$ die Paare mit XOR-Abstand 1 verbindet, ergibt sich:

| Paare mit XOR-Abstand 1 | Vorzeichen von $D_2XD_2$ relativ zu $X$ | Vorzeichen von $D_4XD_4$ relativ zu $X$ |
|---|---:|---:|
| (0,1), (8,9) | −1 | −1 |
| (2,3), (10,11) | −1 | +1 |
| (4,5), (12,13) | +1 | −1 |
| (6,7), (14,15) | +1 | +1 |

Nur die zwei gewünschten Paare liegen gleichzeitig in beiden
Vorzeichenfiltern.

Wir kombinieren deshalb vier Operatoren:

$$
Y=\tfrac14(X-D_2XD_2-D_4XD_4+D_2D_4XD_4D_2).
$$

Wenn die beiden Vorzeichen auf einem Paar $a,b\in\{-1,1\}$ sind,
ist der Koeffizient von $X$ auf diesem Paar

$$
\frac{1-a-b+ab}{4}=\frac{(1-a)(1-b)}4.
$$

| $a$ | $b$ | Koeffizient |
|---:|---:|---:|
| −1 | −1 | 1 |
| −1 | +1 | 0 |
| +1 | −1 | 0 |
| +1 | +1 | 0 |

Damit wirkt $Y$ wie $X$ auf $Q_1$ und ist außerhalb gleich null.
Das ist ein **Vorzeichenfilter**, kein numerisches Näherungsverfahren.

### 5.5 Vom Vorzeichenfilter zur tatsächlichen Phasenfolge

Bisher ist $Y$ die Summe von Operatoren. Wir möchten jedoch nicht mit
einer Summe oder einer großen reellen Matrix arbeiten, sondern mit
einer Folge zulässiger Skalarmultiplikationen.

Die vier Summanden sind blockweise jeweils $X$ oder $-X$,
also kommutieren sie als reelle Operatoren. Deshalb darf man ihre
Exponentialfunktionen multiplizieren. Mit $t=\theta/4$ folgt für
beliebige zwei Filter $D_i,D_j$ und $X=L_m$:

$$
\begin{aligned}
\exp(\theta Y)
&= \exp(tX)
   \exp(-tD_iXD_i)
   \exp(tD_iD_jXD_jD_i)
   \exp(-tD_jXD_j)\\
&= B_m(t)\,D_i B_m(-t)D_i\,
   D_iD_j B_m(t)D_jD_i\,
   D_j B_m(-t)D_j\\
&= B_m(t)D_iB_m(-t)D_jB_m(t)D_iB_m(-t)D_j.
\end{aligned}
$$

In der letzten Zeile wurden nur $D_i^2=D_j^2=I$ und
$D_iD_j=D_jD_i$ benutzt.

Man kann die letzte Zeile auch direkt kontrollieren, ohne Exponentialrechnung:
Wenn man alle $D$-Operatoren nach rechts schiebt, heben sie sich paarweise
auf. Die vier Rotationen erhalten die effektiven Winkel
$t,-at,abt,-bt$ auf jedem Paar. Ihre Summe ist
$t(1-a-b+ab)$: genau $\theta$ auf dem Ziel und null überall sonst.

Da jeder $D$ aus drei Basismultiplikationen besteht, haben wir genau
vier gewöhnliche Drehphasen und vier Dreiergruppen, also **16
elementare Skalarphasen pro isolierter Drehung**. Die Faktoren
werden als Operatoren von rechts nach links angewandt.

Wenn wir den letzten Ausdruck von rechts nach links als Programm lesen,
ist die Reihenfolge:

```text
D_j
B_m(-t)
D_i
B_m(+t)
D_j
B_m(-t)
D_i
B_m(+t)
```

Für das Sedenionenbeispiel ist $i=2,j=4,m=1,t=\theta/4$.
$D_4$ selbst bedeutet Multiplikation mit $e_{12}$, dann $e_8$,
dann $e_4$. $D_2$ bedeutet $e_{10}$, dann $e_8$, dann $e_2$.
Jede $B_1(\pm t)$ ist Multiplikation mit
$\cos t\pm e_1\sin t$. Die Folge besteht somit tatsächlich
nur aus Sedenionen-Skalarmultiplikationen.

### 5.6 Warum funktioniert das für beliebig hohe Dimensionen?

Wir wählen ein beliebiges Ziel $Q_k$ und $m=k$ oder $m=h+k$.
Beide $m$ verbinden in den unteren $\log_2 h$ Indexbits
die Paare $x\leftrightarrow x\mathbin{\mathrm{xor}}k$.

Modulo $h$ – also wenn wir nur diese unteren Bits betrachten – gibt
es $h/2$ solcher disjunkten Paare. Das Ziel ist das Paar $\{0,k\}$.
$D_i$ negiert genau einen Endpunkt am Ziel und am zusätzlichen Paar
$\{i,i\mathbin{\mathrm{xor}}k\}$. Entsprechend wirkt $D_j$.
Konkret muss man also nur zwei verschiedene Nicht-Zielpaare auswählen:

$$
i\ne k,\quad j\ne k,\quad j\ne i,\quad
j\ne i\mathbin{\mathrm{xor}}k,
\quad 1\leq i,j<h.
$$

Für $N\geq16$ ist $h\geq8$, also gibt es mindestens vier Paare
inklusive des Ziels. Wir finden immer zwei andere verschiedene Paare.
Das ist der Grund, warum diese allgemeine Filterkonstruktion bei
Dimension 16 beginnt. In den kleineren Dimensionen brauchen wir den
Filter ohnehin nicht, weil wir die komponierende Norm haben.

Für $m=k$ und $m=h+k$ wirkt der gleiche Filter genau auf $Q_k$.
Die zwei isolierten Drehungen erhalten im Folgenden unterschiedliche
Quaternionenachsen.

### 5.7 Warum ist die Vierergruppe eine Quaternion?

Die vier Basiselemente

$$
\mathbf1=e_0,\qquad
\mathbf i=e_k,\qquad
\mathbf j=e_{h+k},\qquad
\mathbf k=-e_h
$$

bilden genau die Quaternionenbasis. Insbesondere ergibt die Paarregel

$$
\mathbf i\mathbf j=e_k e_{h+k}=-e_h=\mathbf k.
$$

Aus den Basisquadraten und der Antikommutativität folgt die gesamte
Quaternionentabelle. Zum Beispiel ist
$\mathbf i\mathbf k=\mathbf i(\mathbf i\mathbf j)=-\mathbf j$
wegen Abschnitt 4.2, und
$\mathbf k\mathbf j=(\mathbf i\mathbf j)\mathbf j=-\mathbf i$
wegen der rechten Basisquadratregel:

| mal | $\mathbf1$ | $\mathbf i$ | $\mathbf j$ | $\mathbf k$ |
|---|---|---|---|---|
| $\mathbf1$ | $\mathbf1$ | $\mathbf i$ | $\mathbf j$ | $\mathbf k$ |
| $\mathbf i$ | $\mathbf i$ | $-\mathbf1$ | $\mathbf k$ | $-\mathbf j$ |
| $\mathbf j$ | $\mathbf j$ | $-\mathbf k$ | $-\mathbf1$ | $\mathbf i$ |
| $\mathbf k$ | $\mathbf k$ | $\mathbf j$ | $-\mathbf i$ | $-\mathbf1$ |

Die Multiplikation innerhalb dieses isolierten Viererraums ist also
assoziativ, auch wenn die umgebende Algebra es nicht mehr ist.
Die Quaternionkoordinaten einer Cayley-Dickson-Zahl $x$ in $Q_k$ sind

$$
v=(x_0,x_k,x_{h+k},-x_h).
$$

**Achtung auf das Minuszeichen** und auf die vertauschte Reihenfolge
der letzten beiden Komponenten! In dieser Reihenfolge entsprechen
Quaternionenformeln genau der benutzten Cayley-Dickson-Konvention.

Die gefilterte Drehung mit $m=k$ ist Quaternionenlinksmultiplikation
mit $\exp(\theta\mathbf i)$, die mit $m=h+k$ mit
$\exp(\theta\mathbf j)$. Beide lassen alle übrigen Komponenten unverändert.

### 5.8 Wie bekommt man eine beliebige Quaternionenrotation?

Sei $q=a+b\mathbf i+c\mathbf j+d\mathbf k$ mit $|q|=1$.
Wir brauchen nur drei Drehungen um die beiden bekannten Achsen:

$$
q=e^{\alpha\mathbf i}e^{\beta\mathbf j}e^{\gamma\mathbf i}.
$$

Warum reicht das? Quaternionen sind assoziativ, und
$\mathbf j e^{\gamma\mathbf i}=e^{-\gamma\mathbf i}\mathbf j$.
Wir können daher ausmultiplizieren zu

$$
\begin{aligned}
a&=\cos\beta\cos(\alpha+\gamma),\\
b&=\cos\beta\sin(\alpha+\gamma),\\
c&=\sin\beta\cos(\alpha-\gamma),\\
d&=\sin\beta\sin(\alpha-\gamma).
\end{aligned}
$$

Das sind im Wesentlichen zwei gewöhnliche Polarkoordinatenpaare.
Wir setzen

$$
p=\operatorname{atan2}(b,a),\quad
z=\operatorname{atan2}(d,c),\quad
\beta=\operatorname{atan2}(\operatorname{hypot}(c,d),
                            \operatorname{hypot}(a,b))
$$

und lösen die zwei linearen Gleichungen $p=\alpha+\gamma$,
$z=\alpha-\gamma$:

$$
\alpha=\frac{p+z}{2},\qquad\gamma=\frac{p-z}{2}.
$$

Hier steht $\operatorname{hypot}(x,y)=\sqrt{x^2+y^2}$ für die
numerisch robustere Längenberechnung. Falls eines der Koordinatenpaare
aus zwei Nullen besteht, spielt sein Winkel keine Rolle; die
entsprechende Amplitude ist null.

Jede der drei Drehungen lässt sich durch den Vorzeichenfilter
aus 16 Cayley-Dickson-Skalarphasen zusammensetzen. Daher kann
jede Einheitsquaternionen-Linksmultiplikation in $Q_k$ mit höchstens

$$
3\cdot16=48
$$

elementaren Phasen verwirklicht werden, ohne außerhalb von $Q_k$
etwas zu verändern. Man wendet zuerst $\gamma$, dann $\beta$
und zuletzt $\alpha$ an.

Wir haben jetzt die benötigte lokale Operation. Man muss die 48 Phasen
nicht tatsächlich ausrechnen und anwenden: Wir kennen ihre
Gesamtwirkung exakt, nämlich eine gewöhnliche Quaternionenmultiplikation
auf vier Koordinaten und die Identität auf allen anderen.
Genau diese Abkürzung verwendet der Rust-Code.

## 6. Eine beliebig große Zahl normalisieren

### 6.1 Die lokale Operation

Sei $v=(a,b,c,d)$ der aktuelle Quaternionenausschnitt einer Zahl.
Für $v\ne0$ wählen wir

$$
q=v/|v|,\qquad |v|=\sqrt{a^2+b^2+c^2+d^2}.
$$

Das ist eine Einheitsquaternion. In diesem Viererraum gilt

$$
\bar qv=(|v|,0,0,0).
$$

Die vier Komponenten werden also auf die reelle Achse
gedreht, ohne alle **anderen** Komponenten der großen Zahl zu
berühren. Konkret werden die Koordinaten $k,h+k,h$ null,
während Koordinate 0 die Länge der vier Komponenten aufnimmt.

Wir nennen diese Abbildung $P_k$.
Sie ist nicht im Allgemeinen gleich Multiplikation der ganzen
Cayley-Dickson-Zahl mit der eingebetteten Quaternion $\bar q$.
Sie ist präziser: **lokale** Quaternionenlinksmultiplikation,
welche nach Abschnitt 5 als Folge echter Skalarphasen darstellbar ist.

### 6.2 Elimination, Gruppe für Gruppe

Für $N=16$ sieht die Folge so aus:

```text
Schritt 1  Q1 = {0, 1, 8, 9}    -> 1, 8, 9 werden null
Schritt 2  Q2 = {0, 2, 8,10}    -> 2, 8,10 werden null
Schritt 3  Q3 = {0, 3, 8,11}    -> 3, 8,11 werden null
Schritt 4  Q4 = {0, 4, 8,12}    -> 4, 8,12 werden null
Schritt 5  Q5 = {0, 5, 8,13}    -> 5, 8,13 werden null
Schritt 6  Q6 = {0, 6, 8,14}    -> 6, 8,14 werden null
Schritt 7  Q7 = {0, 7, 8,15}    -> 7, 8,15 werden null
```

Die entscheidende Beobachtung: Eine spätere Gruppe berührt
keine der bereits eliminierten Koordinaten $k,h+k$. Nur die
gemeinsamen Koordinaten 0 und $h$ werden wieder benutzt; nach
jedem Schritt ist $h$ wieder null.

Die erste Gruppe sammelt vier Quadrate, jede folgende Gruppe
sammelt zwei weitere Quadrate in die reelle Komponente 0.
Die Operationen erhalten die Gesamtnorm, und am Ende gibt es
nur noch diese nichtnegative reelle Komponente.

Damit haben wir bewiesen:

$$
P_{h-1}\cdots P_2P_1(x)=|x|e_0.
$$

Für jede Dimension $N=2h\geq16$ sind es höchstens $h-1$ lokale
Quaternionenoperationen. Eine Gruppe mit schon nichtnegativer
reeller Komponente und drei Nullen kann übersprungen werden.
Für $x=0$ brauchen wir keine Phasen.

### 6.3 Zahlenbeispiel

Nehmen wir in Dimension 16 die Zahl

$$
x=2e_0+3e_1+4e_8+6e_9+5e_2+12e_{10}.
$$

Nur die ersten beiden Gruppen enthalten nichtreelle Komponenten:

1. $Q_1$: Quaternionkoordinaten $(2,3,6,-4)$.
   Die Länge ist $\sqrt{4+9+36+16}=\sqrt{65}$.
   Die Phase ist die lokale Multiplikation mit
   $(2,-3,-6,4)/\sqrt{65}$.
   Ergebnis:
   $x'=\sqrt{65}e_0+5e_2+12e_{10}$.
2. $Q_2$: Quaternionkoordinaten $(\sqrt{65},5,12,0)$.
   Die Länge ist $\sqrt{65+25+144}=\sqrt{234}$.
   Die Phase ist $(\sqrt{65},-5,-12,0)/\sqrt{234}$.
   Ergebnis: $x''=\sqrt{234}e_0$.
3. Alle anderen Gruppen enthalten nur noch einen nichtnegativen
   reellen Eintrag. Keine weitere Rotation nötig.

Die Ausgangsnorm war tatsächlich $\sqrt{234}$.
Wir haben zwei lokale Quaternionenoperationen verwendet,
also 96 elementare Phasen in der expliziten Darstellung.

### 6.4 Rückwärts und von rechts

Jeder einzelne Schritt ist invertierbar: Statt mit $\bar q$
multipliziert man lokal mit $q$. Um die ganze Folge rückgängig
zu machen, muss man auch die Reihenfolge umkehren.

```text
Reduktion:       x  -> P1 -> P2 -> ... -> Ph-1 -> |x|
Rekonstruktion:  |x| -> Ph-1^-1 -> ... -> P2^-1 -> P1^-1 -> x
```

Im Rust-Code heißen diese Funktionen `reduce_left` und `restore_left`.

Eine Folge von **rechts** wirkenden Phasen ergibt sich automatisch
aus der Konjugation, denn $\overline{p\bar y}=y\bar p$.
Dazu konstruieren wir zunächst eine Linksphasenfolge für $\bar x$.
Dann definieren wir die Rechtsreduktion durch

$$
\operatorname{right}(y)
=\overline{\operatorname{left}(\bar y)}.
$$

Sie bildet $x$ auf $|x|$ ab und wirkt in der expliziten Darstellung
durch aufeinanderfolgende Rechtsmultiplikationen mit den konjugierten
Linksphasen. Die Reihenfolge der Anwendung bleibt gleich; bei der
Inversion wird die Folge wieder umgedreht.

Das funktioniert für alle Dimensionen. Wir müssen keinen
Nullteiler und kein beliebiges Cayley-Dickson-Element invertieren.

## 7. Von der Zahl zur 2×2-Matrix

Jetzt benötigen wir den Vorzeichenfilter nicht mehr direkt.
Wir wissen bereits:

> Zu jedem Eintrag $x$ gibt es eine umkehrbare links und rechts
> wirkende Phasenfolge, die $x$ auf die reelle Zahl $|x|$ bringt
> und alle anderen auf sie angewandten Einträge längenerhaltend
> transformiert.

Wir verwenden diese Aussage viermal. Die kleinen Buchstaben in den
Matrizen stehen im Folgenden für beliebige Cayley-Dickson-Zahlen,
$r_1,r_2,r,s,t$ dagegen für nichtnegative reelle Zahlen.

### Schritt 1: Erste Spalte reell machen

Ausgangspunkt:

$$
A=\begin{pmatrix}a&b\\c&d\end{pmatrix}.
$$

Wähle die linke Phasenfolge $P_0$ für $a$ und $P_1$ für $c$.
Wende jede Folge auf **die ganze zugehörige Zeile** an.

$$
\begin{pmatrix}a&b\\c&d\end{pmatrix}
\longrightarrow
B=\begin{pmatrix}|a|&P_0(b)\\|c|&P_1(d)\end{pmatrix}
 =\begin{pmatrix}r_1&b'\\r_2&d'\end{pmatrix}.
$$

Da die Folgen isometrisch sind, bleibt die Frobeniusnorm
der Gesamtmatrix erhalten. Die Folgen für beide Zeilen
werden als `initial_left[0]` und `initial_left[1]` gespeichert.

### Schritt 2: Unteren linken Eintrag eliminieren

Die erste Spalte ist jetzt ein gewöhnlicher reeller Vektor $(r_1,r_2)$.
Sei $r=\sqrt{r_1^2+r_2^2}$. Für $r>0$ wählen wir

$$
g_c=r_1/r,\qquad g_s=r_2/r,\qquad
G=\begin{pmatrix}g_c&g_s\\-g_s&g_c\end{pmatrix}.
$$

Für $r=0$ nehmen wir $G=I$. Das ist die gewöhnliche Givens-Rotation:

$$
GB=
\begin{pmatrix}
r & g_cb'+g_sd'\\
0 & -g_sb'+g_cd'
\end{pmatrix}
=\begin{pmatrix}r&u\\0&v\end{pmatrix}.
$$

Die Multiplikationen mit $g_c,g_s$ sind rein reelle Skalierungen.
Daher funktioniert diese Gleichung ungeachtet der Nichtassoziativität
der Matrikeleinträge. Die Rotation wirkt auf jedes Paar entsprechender
Zeilenkoordinaten orthogonal. Der Code speichert `givens = [g_c, g_s]`.

### Schritt 3: Oberen rechten Eintrag reell machen

Wir bestimmen eine **rechte** Phasenfolge $E$ für $u$.
Wende die Folge auf beide Einträge der zweiten Spalte an:

$$
\begin{pmatrix}r&u\\0&v\end{pmatrix}
\longrightarrow
\begin{pmatrix}r&|u|\\0&E(v)\end{pmatrix}
=\begin{pmatrix}r&s\\0&w\end{pmatrix}.
$$

Die erste Spalte bleibt unverändert. Wir haben jetzt drei reelle
Einträge; lediglich der untere rechte kann noch hyperkomplex sein.
Die Folge ist `right` im Ergebnis.

### Schritt 4: Unteren rechten Eintrag reell machen

Nun wählen wir eine linke Phasenfolge $F$ für $w$ und wenden sie
auf beide Einträge der zweiten Zeile an. Eine lineare isometrische
Abbildung lässt null unverändert:

$$
\begin{pmatrix}r&s\\0&w\end{pmatrix}
\longrightarrow H=\begin{pmatrix}r&s\\0&|w|\end{pmatrix}
=\begin{pmatrix}r&s\\0&t\end{pmatrix}.
$$

Die Folge heißt `final_left`. Weil $E$ eine Isometrie ist, gilt
$|w|=|v|$.

**Jetzt ist die ganze Matrix reell!** Es spielt keine Rolle, ob
die Ausgangszahlen zwei, acht, sechzehn oder tausend Komponenten hatten
(solange ihre Dimension eine Zweierpotenz ist).

Hier ist der gesamte Weg als Schema. Kästchen mit $\mathbb R$ stehen
für reelle Einträge, $*$ für beliebige hyperkomplexe Einträge:

```text
 [ *  * ]  P0, P1   [ R  * ]    G     [ R  * ]
 [ *  * ] --------> [ R  * ] -------> [ 0  * ]

                         E     [ R  R ]    F     [ R  R ]
                      -------> [ 0  * ] -------> [ 0  R ]

                               reelle SVD        [ σ1   0 ]
                         ----------------------> [  0  σ2 ]
```

### Schritt 5: Gewöhnliche reelle SVD

Für die reelle bidiagonale Matrix $H$ genügt eine reelle 2×2-SVD.

Man kann auch die zwei nichtnegativen Werte direkt herleiten:

$$
H^TH=\begin{pmatrix}r^2&rs\\rs&s^2+t^2\end{pmatrix}.
$$

Die Quadrate der Singulärwerte sind die beiden Eigenwerte
dieser symmetrischen Matrix. Ihre Spur ist

$$
T=r^2+s^2+t^2,
$$

ihre Determinante ist $r^2t^2$. Das charakteristische Polynom
lautet $\lambda^2-T\lambda+r^2t^2=0$. Mit der quadratischen
Lösungsformel folgt

$$
\lambda_{\pm}=\frac{T\pm\sqrt{T^2-4r^2t^2}}2,
\qquad
\sigma_1=\sqrt{\lambda_+},\quad\sigma_2=\sqrt{\lambda_-}.
$$

Das sind die Werte in exakter Arithmetik. Die direkte Formel für
$\lambda_-$ ist bei kleinen Werten wegen Auslöschung unvorteilhaft.
Die Bibliothek verwendet deshalb den bereits vorhandenen skalierten
analytischen 2×2-SVD-Kern, anstatt diese naive quadratische Formel
auszuwerten.

Auch die zugehörigen Rotationen sind analytisch: Für eine symmetrische
Matrix $S=\begin{pmatrix}p&z\\z&q\end{pmatrix}$ erhält man eine
Eigenvektorachse über den Halbwinkel

$$
\phi=\tfrac12\operatorname{atan2}(2z,p-q)
$$

(bei $p=q$ und $z=0$ ist jede Achse zulässig).
Damit lassen sich die Spalten von $V$ wählen.
Die normierten Spalten von $HV$ ergeben für von null verschiedene
Singulärwerte die Spalten von $U$. Bei einem Nullsingulärwert
vervollständigt man die bereits bekannte Spalte orthogonal; bei
der Nullmatrix kann man beide Identitäten wählen.
Der Code nutzt eine entsprechende analytische Gram-Rotation und
prüft Rekonstruktion sowie Orthogonalität.

Das Ergebnis ist

$$
H=U\Sigma V^T.
$$

Wie immer ist das Ergebnis nicht eindeutig bezüglich der Vorzeichen
der Singulärvektoren, bei gleichen Werten auch nicht bezüglich ihrer
Richtung. Die konkrete Bibliotheksroutine legt eine Auswahl fest.

### Schritt 6: Die ursprüngliche Matrix rekonstruieren

Wir merken uns **alle** Phasenfolgen, die Givens-Rotation, $U$,
$V^T$ und die beiden Werte. Das ist unsere Zerlegung.

Bezeichne die reellen linearen Matrixaktionen der ersten beiden
Zeilenphasen gemeinsam mit $\mathcal P$, der Givens-Rotation mit
$\mathcal G$, der rechten Phasenfolge mit $\mathcal E$ und der
letzten linken Phasenfolge mit $\mathcal F$.
Dann lautet die Vorwärtsrichtung

$$
\mathcal F\circ\mathcal E\circ\mathcal G\circ\mathcal P(A)
=U\Sigma V^T.
$$

Der kleine Kreis bedeutet Funktionskomposition: rechts beginnt man.
Rückwärts lautet die **exakte** Faktorisierung

$$
A=\mathcal P^{-1}\circ\mathcal G^{-1}\circ\mathcal E^{-1}
\circ\mathcal F^{-1}(U\Sigma V^T).
$$

Als Programm:

1. Bilde den reellen Kern $(U\Sigma)V^T$.
2. Wende die inverse Folge $F^{-1}$ auf die zweite Zeile an.
3. Wende die inverse Folge $E^{-1}$ auf die zweite Spalte an.
4. Multipliziere von links mit $G^T$.
5. Wende $P_0^{-1}$ auf die erste und $P_1^{-1}$ auf die zweite
   Zeile an.

Das ist `reconstruct()`. Die einzelnen inversen Phasenfolgen
laufen selbst wieder in inverser Reihenfolge.

**Niemals** darf man alle Phasen einer Zeile zuerst als
Cayley-Dickson-Zahlen miteinander multiplizieren und dann mit
dem Matrikeleintrag. Für zwei linke Phasen gilt im Allgemeinen

$$
p_2(p_1x)\ne(p_2p_1)x.
$$

Genau deswegen verwenden wir Operatoren bzw. geordnete Listen von
Skalarmultiplikationen und keine unparenthesierte Drei-Faktor-SVD
der hyperkomplexen Matrix.

## 8. Ein komplett durchgerechnetes Sedenionenbeispiel

Jetzt setzen wir alle Teile zusammen. Die Beispiele in Abschnitt 6
zeigten eine einzelne Zahl; hier benutzen wir alle vier Phasenfolgen.

Die ganze Matrix lautet

$$
A=
\begin{pmatrix}
3e_1 & 3e_3-4e_4\\
4e_2 & 4e_3+3e_4
\end{pmatrix}.
$$

Wir rechnen in Dimension 16 mit $h=8$.

### 8.1 Erste Spalte

Für $3e_1$ brauchen wir genau eine lokale Quaternionenoperation
auf $Q_1$. Dort lautet der Quotient $q=e_1$,
die Linksphase ist lokal $-e_1$. Sie macht aus $3e_1$ die
reelle Zahl 3. Weil die Indizes 3 und 4 außerhalb von $Q_1$
liegen, lässt sie den zweiten Eintrag derselben Zeile unverändert.

Für $4e_2$ funktioniert es analog auf $Q_2$, mit $q=e_2$.
Die erste Spalte wird reell:

$$
B=
\begin{pmatrix}
3 & 3e_3-4e_4\\
4 & 4e_3+3e_4
\end{pmatrix}.
$$

### 8.2 Givens-Rotation

Die Länge der ersten Spalte lautet $\sqrt{3^2+4^2}=5$.
Deshalb

$$
G=\begin{pmatrix}3/5&4/5\\-4/5&3/5\end{pmatrix}.
$$

Wir multiplizieren die beiden Zeilen:

$$
\begin{aligned}
(3/5)(3e_3-4e_4)+(4/5)(4e_3+3e_4)&=5e_3,\\
(-4/5)(3e_3-4e_4)+(3/5)(4e_3+3e_4)&=5e_4.
\end{aligned}
$$

Damit ist

$$
GB=\begin{pmatrix}5&5e_3\\0&5e_4\end{pmatrix}.
$$

### 8.3 Rechte Phase auf der zweiten Spalte

Auf der Gruppe $Q_3$ wird lokal von rechts mit $-e_3$
multipliziert. Das ergibt $(5e_3)(-e_3)=5$.
$5e_4$ liegt außerhalb der Gruppe und bleibt unverändert:

$$
\begin{pmatrix}5&5\\0&5e_4\end{pmatrix}.
$$

### 8.4 Letzte lokale linke Phase

Auf der Gruppe $Q_4$ wird lokal von links mit $-e_4$
multipliziert. Das ergibt $5$ in der unteren rechten Ecke.
Die untere linke Ecke ist und bleibt null.

$$
H=\begin{pmatrix}5&5\\0&5\end{pmatrix}.
$$

In exakter Arithmetik verwendete die gesamte Reduktion genau vier lokale
Quaternionenoperationen (eine pro Phasenfolge), also 192
elementare Phasen in ihrer unsimplifizierten expliziten Expansion.
In f64 können Rundungsreste zusätzliche kleine lokale Operationen
veranlassen.
Zählt man Realrotationen als eigene Operationen, kommt die
Givens-Rotation hinzu, und anschließend noch die reelle SVD.

### 8.5 Die zwei Werte berechnen

$$
H^TH=25\begin{pmatrix}1&1\\1&2\end{pmatrix}.
$$

Die Eigenwerte erfüllen

$$
\lambda^2-75\lambda+625=0,
$$

also

$$
\sigma_1=5\sqrt{\frac{3+\sqrt5}{2}}
          =\frac52(1+\sqrt5)\approx8.0901699437,
$$

$$
\sigma_2=5\sqrt{\frac{3-\sqrt5}{2}}
          =\frac52(\sqrt5-1)\approx3.0901699437.
$$

Die Eigenvektoren sind ebenfalls einfach. Mit
$\varphi=(1+\sqrt5)/2$ (dem goldenen Schnitt) können wir etwa

$$
V=\frac{1}{\sqrt{1+\varphi^2}}
   \begin{pmatrix}1&-\varphi\\\varphi&1\end{pmatrix}
$$

wählen. Die Spalten sind orthonormierte Eigenvektoren für
$\sigma_1^2$ und $\sigma_2^2$. Setze

$$
U=HV\operatorname{diag}(1/\sigma_1,1/\sigma_2)
$$

und es folgt $H=U\Sigma V^T$. Andere Vorzeichenauswahlen können
gleichwertige $U,V$ liefern.

Kontrolle der Norm:

$$
\sigma_1^2+\sigma_2^2=75=
9+(9+16)+16+(16+9)=\|A\|_F^2.
$$

### 8.6 Probe: Rückrechnung

Wir starten wieder bei $H=(U\Sigma)V^T$.

1. Lokale inverse Linksphase auf $Q_4$ macht aus 5 unten rechts
   wieder $5e_4$.
2. Lokale inverse Rechtsphase auf $Q_3$ macht aus 5 oben rechts
   wieder $5e_3$. $5e_4$ bleibt unverändert.
3. $G^T$ macht aus der ersten Spalte $(5,0)$ wieder $(3,4)$ und
   aus der zweiten $(5e_3,5e_4)$ wieder
   $(3e_3-4e_4,4e_3+3e_4)$.
4. Die inversen lokalen Linksphasen auf $Q_1,Q_2$ machen aus
   den Zahlen 3 und 4 wieder $3e_1$ und $4e_2$. Die übrigen
   Komponenten bleiben unverändert.

Damit erhalten wir exakt wieder die ursprüngliche Sedenionenmatrix.

## 9. Was sind die zwei PF-Werte?

### 9.1 Frobeniusnorm und Diagonalisierung sind gesichert

Wir betrachten die Matrixkoeffizienten als einen einzigen reellen
Vektor mit $4N$ Komponenten. Dessen Länge ist die Frobeniusnorm

$$
\|A\|_F^2=|a|^2+|b|^2+|c|^2+|d|^2.
$$

Jede Skalarphase erhält die Länge des betroffenen Eintrags, jede
reelle Zeilen-/Spaltenrotation die gemeinsame Länge aller
betroffenen Komponenten. Also ist die gesamte
Vorwärts- und Rückwärtstransformation orthogonal in diesem
Koeffizientenraum. Daher gilt in exakter Arithmetik

$$
\boxed{\|A\|_F^2=\sigma_1^2+\sigma_2^2.}
$$

Die PF-Werte sind die gewöhnlichen reellen Singulärwerte
des ausgewählten Kerns $H$. Bei reellen Einträgen stimmen sie
mit der gewohnten 2×2-SVD überein.

### 9.2 Warum ist das nicht die gewöhnliche Operator-SVD?

Ein 2×2-Matrixausdruck $A$ über $A_N$ definiert auch eine andere
mathematische Abbildung:

$$
T_A(x,y)=(ax+by,cx+dy),\qquad x,y\in A_N.
$$

Aufgefasst als reeller linearer Operator ist das eine
$2N\times2N$-Matrix, mit den linken Multiplikationsoperatoren
der vier Einträge als Blöcken. Ihre gewöhnliche SVD hat
$2N$ Singulärwerte.

Die Phasenoperationen an den **Einträgen** von $A$ wirken nicht
notwendig als orthogonale Links-/Rechtsmultiplikation an dieser
Operatormatrix. Die Identität $L_{pa}=L_pL_a$, die man dafür gern
verwenden würde, gilt ohne Assoziativität gerade nicht allgemein.

Ein konkretes Beispiel mit Nullteilern in Dimension 16:
Setze $x=e_3+e_{10}$ und $y=e_6-e_{15}$. Die in Abschnitt 2
angegebene Multiplikationsregel ergibt

$$
\begin{aligned}
xy &= e_3e_6-e_3e_{15}+e_{10}e_6-e_{10}e_{15}\\
   &= e_5-e_{12}+e_{12}-e_5=0.
\end{aligned}
$$

Beide Zahlen sind ungleich null! Betrachte nun $A=\operatorname{diag}(x,1)$.
Die PF-Zerlegung hat die zwei positiven Werte $\sqrt2$ und $1$, denn
die Phasenfolge bringt $x$ auf seine Länge. Aber $T_A(y,0)=(0,0)$.
Der reelle Operator $T_A$ ist also singulär und hat mindestens
einen gewöhnlichen Singulärwert null.

Das zeigt handfest, warum wir die zwei PF-Werte nicht als vollständiges
Operatorspektrum interpretieren dürfen, und warum PF-Werte
nicht allgemein den Rang dieses Operators bestimmen.

Wir behaupten auch nicht, dass die beiden PF-Werte unabhängig von
der gewählten Normalisierungsstrategie sind. Das Ergebnis
unseres Algorithmus entsteht aus der konkret festgelegten Reihenfolge
der Quaternionengruppen und Phasenkonstruktion.

## 10. Faktoranzahl und Aufwand

### 10.1 Wie viele Faktoren werden benötigt?

Für $N\geq16$ hat jede Normalisierungsfolge maximal $N/2-1$
lokale Quaternionenoperationen, jede zu 48 elementaren Skalarphasen
expandierbar. Der Matrixalgorithmus benutzt maximal vier solcher Folgen.

| Dimension $N$ | Lokale Quaternionenoperationen je Folge, höchstens | Elementare Skalarphasen je Folge, höchstens | Elementare Skalarphasen für alle vier Folgen, höchstens |
|---:|---:|---:|---:|
| 16 | 7 | 336 | 1.344 |
| 32 | 15 | 720 | 2.880 |
| 64 | 31 | 1.488 | 5.952 |
| 128 | 63 | 3.024 | 12.096 |
| 256 | 127 | 6.096 | 24.384 |
| 1024 | 511 | 24.528 | 98.112 |

Dazu kommen die drei reellen orthogonalen Matrizen $G,U,V^T$ und
die reelle Diagonale. Für $N=1,2,4,8$ braucht jede nichttriviale
Skalarnormalisierung nur eine gewöhnliche Skalarphase.
Eine gemeinsame Zeilenstufe enthält die zwei unabhängigen
Zeilenfolgen.

Die Tabelle zählt **einzelne Skalarmultiplikationen in der
expliziten Expansion**, nicht gewöhnliche 2×2-Matrixfaktoren.
Die Schranke ist nicht minimal. Zum Beispiel überspringt der
Algorithmus bereits normalisierte Quartette, und viele der
expliziten Faktoren können sich vereinfachen. Die bestehenden
[spezialisierten Oktonionen-](../README-PF-SVD.md) und
[Sedenionenzerlegungen](sedenion-pf-svd22.md) kommen mit wesentlich
weniger expliziten Faktoren aus. Sie bleiben deshalb nützlich.

### 10.2 Warum ist der kompakte Algorithmus linear?

Man könnte jede Phase als komplette Zahl mit $N$ Komponenten
aufschreiben. Das wären $O(N)$ Phasen mit jeweils $N$
Komponenten, mithin $O(N^2)$ Speicher. Die naive
Cayley-Dickson-Multiplikation hat zudem $N^2$ Komponentenpaare
und berechnet jedes Vorzeichen rekursiv.

Aber der Vorzeichenfilter beweist, dass seine 48 Skalarphasen
zusammen genau dieselbe Wirkung haben wie eine gewöhnliche
Quaternionenmultiplikation auf vier Komponenten. Eine solche
Operation kostet unabhängig von $N$ eine feste Anzahl reeller
Operationen.

Wir speichern pro lokaler Operation nur:

- den Gruppenindex $k$;
- die vier Koeffizienten einer Einheitsquaternion.

Damit ergeben sich $O(N)$ Zeit und Speicher für die kompakte
Phasenkonstruktion, Anwendung und Inversion. Das Einlesen der
$4N$ Matrixkomponenten, die reelle Zeilenrotation und die
Residualprüfung benötigen ebenfalls linear viele Operationen.
Die reelle 2×2-SVD benötigt einen dimensionsunabhängigen Aufwand.

Wir müssen keine $N\times N$-Matrizen, keine vollständigen
Multiplikationstabellen und keine großen Eigenwertprobleme
berechnen. Auch die Winkel der Euler-Darstellung werden für
den kompakten Pfad nicht benötigt; nur für eine explizite
Expansion werden sie ausgewertet.

Die Komplexität bezieht sich auf reelle Grundoperationen bei
fester numerischer Präzision und auf diese kompakte Darstellung
der PF-SVD. Sie behauptet weder optimale Faktorzahlen noch
gemessene Laufzeitüberlegenheit, noch eine lineare klassische
SVD eines beliebigen dichten reellen Operators.

## 11. Vom Beweis zum Rust-Code

### 11.1 Welche Datei implementiert welchen Teil?

| Datei | Aufgabe |
|---|---|
| [cayley_dickson.rs](../src/cayley_dickson.rs) | Zahl mit $N$ Komponenten, Konjugation, Norm, XOR-Rekursion, allgemeine Multiplikation |
| [cayley_dickson_phase.rs](../src/cayley_dickson_phase.rs) | Lokale Quaternionenphasen, die kompakte Sequenz, explizite Faktoren und Inversion |
| [cayley_dickson_pf_svd22.rs](../src/cayley_dickson_pf_svd22.rs) | Matrixreduktion, reelle SVD und Rekonstruktion |
| [svd22generic.rs](../src/svd22generic.rs) | Existierender analytischer realer 2×2-SVD-Kern |
| [cayley_dickson_pf_svd22_test.rs](../tests/cayley_dickson_pf_svd22_test.rs) | Tests der Arithmetik, Isometrien, Expansion und Matrixrekonstruktion |

### 11.2 Die Schleife über die Quartette als Pseudocode

```text
function make_left_phases(x):
    h = N/2  # half the number of coordinates
    if x == 0:
        return empty_sequence

    if N <= 8:
        return one_phase_sequence(x / norm(x))

    w = x
    phases = []

    for k in 1 .. N/2 (exclusive upper bound):
        v = (w[0], w[k], w[h+k], -w[h])
        if v is already nonnegative real:
            continue
        r = norm(v)
        q = v / r
        phases.append((k, q))
        w[0] = r
        w[k] = w[h+k] = w[h] = 0

    return phases

function reduce_left(phases, x):
    for (k,q) in phases:
        v = quartet(x,k)
        set_quartet(x,k, quaternion_mul(conj(q),v))
    return x
```

Die Darstellung einer `Step::Quaternion`-Phase enthält $q$,
nicht $\bar q$. Bei der Reduktion benutzt `apply_step()`
die Konjugierte, bei der Inversion $q$ selbst.
Bei `Step::Small` wirkt stattdessen gewöhnliche Skalarenmultiplikation
mit der passenden Phase.

`for_left()` setzt in der Konstruktionskopie die eliminierten
Koordinaten bewusst auf exakt null. Es ist eine analytisch bekannte
Pivotlänge. Die tatsächliche Anwendung auf beliebige Eingabewerte
berechnet die Quaternionenmultiplikationen normal.
Der Code skaliert zusätzlich die Kopie und die lokalen Vektoren
numerisch robust. Der echte Matrixreduktionspfad wird anschließend
gegen den erwarteten reellen Kern geprüft.

### 11.3 Die Matrixzerlegung ausprobieren

Das vollständige Beispiel aus Abschnitt 8 funktioniert mit dem
gleichen API in jeder Zweierpotenzdimension ab 16:

```rust
use smallmatrix4::{
    cayley_dickson::CayleyDickson,
    cayley_dickson_pf_svd22::CayleyDicksonMatrix22,
};

type Cd = CayleyDickson<16>;
type Mat = CayleyDicksonMatrix22<16>;

let e1 = Cd::basis(1);
let e2 = Cd::basis(2);
let e3 = Cd::basis(3);
let e4 = Cd::basis(4);

let a = Mat::new(
    e1.scale(3.0),
    e3.scale(3.0) - e4.scale(4.0),
    e2.scale(4.0),
    e3.scale(4.0) + e4.scale(3.0),
);

let f = a.pf_svd().expect("finite PF-SVD");
let [s1, s2] = f.singular_values;
let phi = (1.0 + 5.0_f64.sqrt()) / 2.0;
assert!((s1 - 5.0 * phi).abs() < 1e-12);
assert!((s2 - 5.0 / phi).abs() < 1e-12);

let reconstructed = f.reconstruct();
for (actual, expected) in reconstructed.rows.into_iter().flatten()
    .zip(a.rows.into_iter().flatten())
{
    assert!((actual - expected).norm() < 1e-12);
}
```

Für Dimension 32, 64 oder 128 ändert man beide Typaliase
entsprechend. Nicht jede Eingabe benutzt alle Dimensionen; für einen
Test großer Dimensionen kann man auch einen hohen Basisindex belegen.

**Achtung:** Im Beispiel gilt die konkrete Herleitung für Dimension
16. Für die verwendeten niedrigen Basisindizes liefert die allgemeine
Konstruktion in höheren Dimensionen dieselben zwei Werte; in der
allgemeinen Situation können unterschiedliche Normalisierungsstrategien
andere reelle Kerne ergeben.

### 11.4 Die expliziten Phasen anschauen

Als Beispiel kann man die für den ersten Eintrag erstellte
Linksphasenfolge expandieren:

```rust
let p = &f.initial_left[0];
println!("local steps: {}", p.step_count());
println!("scalar factors: {}", p.scalar_factor_count());

let factors = p.expanded_left_factors();
let mut x = a.rows[0][0];
for phase in &factors {
    x = *phase * x;
}
assert!((x - Cd::from_real(3.0)).norm() < 1e-12);

// Inversion: konjugieren und in umgekehrter Reihenfolge anwenden.
for phase in factors.iter().rev() {
    x = phase.conj() * x;
}
assert!((x - a.rows[0][0]).norm() < 1e-12);
```

Analog ist für eine Rechtsfolge `expanded_right_factors()`
zu verwenden, wobei die Anwendung jetzt `x = x * phase` lautet.
Die Liste ist bereits in **Anwendungsreihenfolge**, nicht in
algebraisch von links nach rechts geschriebenen Produktreihenfolge.

Die explizite Expansion ist nützlich zur Kontrolle der mathematischen
Behauptung, bei großen Dimensionen jedoch deutlich teurer. Für normale
Anwendungen sollte man `reduce_left`, `reduce_right`,
`restore_left` und `restore_right` beziehungsweise
`pf_svd()` und `reconstruct()` verwenden.

### 11.5 Numerik und Tests

In Gleitkommaarithmetik sind Resultate im Allgemeinen nicht exakt.
Der Matrixalgorithmus skaliert zunächst relativ zur größten
absoluten Eingabekomponente. Er prüft sowohl den durch Anwendung
entstehenden reellen Kern als auch die skalierte Rekonstruktion.
Die Toleranz ist

$$
2048\,\varepsilon_{64}\max(1,N/16)\,\|A_{\rm skaliert}\|_F
$$

für die Abweichung im Frobeniusmaß (hier ist $N/16$ in den
unterstützten großen Dimensionen ganzzahlig). Diese ist eine
Akzeptanzschranke, keine Behauptung, dass man sie ausschöpft.

Der verwendete analytische SVD-Kern arbeitet ebenfalls mit einer
eigenen Residualprüfung und kann sehr kleine zweite Werte auf
null abschneiden. Bei nichtendlichen Eingaben oder gescheiterten
Prüfungen gibt die Matrixmethode `None` zurück. Bei extremen
Ausgabeskalen sind Rundung, Unterlauf oder nicht darstellbare
Ausgabe möglich. Die Zweierpotenzbedingung wird bei
Skalarkonstruktion geprüft.

Die Regressionstests können mit

```bash
cargo test --test cayley_dickson_pf_svd22_test
cargo test
cargo clippy
```

ausgeführt werden. Sie decken unter anderem ab:

- Dimensionen 1, 2, 4, 8, 16, 32, 64, 128, 256 und 1024.
- Übereinstimmung der Multiplikation mit den spezialisierten Typen.
- Basisisometrien und Nullteiler.
- Links- und Rechtsphasennormalisierung sowie Inversion.
- Übereinstimmung expliziter Skalarmultiplikationen mit kompakten
  Quaternionenoperationen.
- Nullmatrix, Rangmangel im reellen Kern, sehr kleine und große
  Skalierungen sowie Rekonstruktion.

## 12. Grenzen und offene Fragen

Damit ist die Konstruktion für die ganze reelle Cayley-Dickson-Familie
hergeleitet: Nicht die Algebra als Ganzes muss assoziativ sein,
sondern wir isolieren kleine assoziative Quaternionenräume und
nutzen die Eigenschaften der reellen Operatorenkomposition.

Die Aussage gilt für $N=2^n$, nicht für jede beliebige
reell dimensionierte Algebra mit irgendeiner Multiplikationsregel.
Sie gilt für beliebige 2×2-Matrizen über diesen Algebren in
exakter Arithmetik. Die Implementierung arbeitet mit endlicher
Gleitkommapräzision.

Interessante offene Fragen sind:

- Lässt sich die Zahl der **expliziten** Skalarphasen erheblich
  verkleinern, insbesondere in Dimensionen 32 und größer?
- Gibt es eine kanonische Wahl der Phasenfolgen, die bestimmte
  PF-Werte algebraisch charakterisiert?
- Kann eine ähnliche konstruktive Diagonalisierung für größere
  Matrizen hergeleitet werden, ohne bereits erzeugte Nullen wieder
  zu zerstören?
- Lassen sich aus der PF-Darstellung Aussagen über das tatsächliche
  reelle Operatorspektrum gewinnen?

Die vorliegende Konstruktion beantwortet diese offenen Fragen
noch nicht. Insbesondere stellt sie keine rekursive klassische
SVD beliebiger reeller Matrizen dar und beansprucht keine
Originalität im Sinne einer abgeschlossenen Literaturrecherche.
