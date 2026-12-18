# Das Matrixsignum in 2×2-Blöcken

## Wozu braucht man das?

Stell dir eine Maschine vor, die manche Richtungen streckt und andere
zusätzlich umkehrt. Das Signum entfernt die Größen der Streckungen.
Eine Umkehrung bleibt erhalten. Bei einer einzelnen Zahl wird aus −7
also −1 und aus 3 wird +1. Bei einer symmetrischen Matrix sind die
entscheidenden Richtungen ihre Eigenvektoren. Die Vorzeichen einzelner
Tabelleneinträge sagen darüber wenig aus.

Für eine reelle symmetrische Matrix X ohne Eigenwert null gilt

$$
X=Q\,\mathrm{diag}(\lambda_i)Q^T,\qquad
S=\mathrm{sign}(X)=Q\,\mathrm{diag}(\mathrm{sign}(\lambda_i))Q^T.
$$

Q hat orthonormale Spalten. Diese Formel definiert unser Ziel. Die beiden
Verfahren unten kommen ohne vorherige Eigenwertzerlegung aus.

Ein Beispiel aus der SVD: Wir wollen die Singulärwerte einer Matrix M
oberhalb von 3 von denen unterhalb von 3 trennen. Dafür kann man
$X=M^T M-9I$ wählen, falls kein Singulärwert genau 3 ist.
Dann behält $(I+S)/2$ die rechten Singulärrichtungen oberhalb von 3
und setzt die übrigen auf null. $(I-S)/2$ macht das Gegenteil.
Diese beiden Abbildungen heißen Projektoren. Um eine vollständige SVD
zu erhalten, fehlen noch Basen der Teilräume, die weitere Zerlegung
innerhalb der Gruppen und die linken Singulärvektoren. Die Gram-Matrix
quadriert die Konditionszahl. Das Beispiel dient der Anschauung.

## Welchen Aufruf nehme ich?

| Eingabe | Verfahren | Ergebnis |
|---|---|---|
| Symmetrische 2×2-Matrix aus f64 | block_sign | Analytische Formel |
| 4×4, 8×8 usw. mit der unten beschriebenen Symmetrie | block_sign | Rekursion bis zur analytischen Formel |
| Allgemeine reelle symmetrische Matrix mit bekannten Spektralschranken | rational_sign | Näherung mit vorab festgelegtem Aufwand |

Beide Wege verwenden nur Rust und f64. Das Modul braucht keine zusätzliche
Bibliothek. Es ist für kleine dichte Matrizen gedacht. Die Schachtelung
allein erzeugt keine komprimierte Hierarchie mit niedrigen Blockrängen.

## Schritt 1. Das Blatt des Baums

Für eine symmetrische 2×2-Matrix schreiben wir

$$
X=\begin{pmatrix}a&b\\b&d\end{pmatrix}
=cI+D,\quad c=(a+d)/2,\quad
D=\begin{pmatrix}x&b\\b&-x\end{pmatrix},\quad x=(a-d)/2.
$$

Durch Ausmultiplizieren sieht man, dass $D^2=(x^2+b^2)I$.
Setze $r=\sqrt{x^2+b^2}$. Die Eigenwerte von X sind $c+r$ und $c-r$.

* Für $c>r$ sind beide positiv. Das Ergebnis ist I.
* Für $c<-r$ sind beide negativ. Das Ergebnis ist −I.
* Für $|c|<r$ haben sie verschiedene Vorzeichen. Dann ist $S=D/r$,
  denn die Eigenwerte von D sind genau $+r$ und $-r$.
* Bei Gleichheit ist ein Eigenwert null. Diesen Fall lehnt die API ab.

## Schritt 2. Wann lässt sich die Dimension halbieren?

Seien A und B gleich große symmetrische Blöcke. Der Trick funktioniert für

$$
X=\begin{pmatrix}A&B\\B&A\end{pmatrix}.
$$

Vertauscht man die beiden Eingabehälften, vertauschen sich auch die
Ausgabehälften. Stell dir zwei Lautsprecher vor. Für das gemeinsame
Signal (u,u) wirkt auf beiden Seiten A+B. Für das Gegensignal (u,−u)
wirkt A−B, mit umgekehrtem Vorzeichen auf der zweiten Seite.
Jedes Eingangspaar lässt sich aus einem gemeinsamen Signal und einem
Gegensignal zusammensetzen.

Die normierte Summe und Differenz bilden die orthogonale Transformation

$$
H=\frac{1}{\sqrt{2}}\begin{pmatrix}I&I\\I&-I\end{pmatrix},
\qquad H^T X H=\mathrm{diag}(A+B,A-B).
$$

Dafür muss AB nicht gleich BA sein. Setze $P=\mathrm{sign}(A+B)$
und $N=\mathrm{sign}(A-B)$. Zurücktransformieren ergibt

$$
S=\frac12\begin{pmatrix}P+N&P-N\\P-N&P+N\end{pmatrix}.
$$

Bei 8×8 müssen die beiden **neuen** 4×4-Matrizen wieder dieselbe
Blockform besitzen. Das gilt auf jeder Ebene oberhalb von 2×2.
Eine allgemeine Aufteilung in vier Quadranten reicht nicht.
Beispielsweise wird bei Diagonalblöcken A und C und symmetrischem
Nebenblock B nach der Transformation der Nebenblock (A−C)/2.
Er verschwindet genau für A=C.

## Schritt 3. Ein vollständiges 4×4-Beispiel

$$
A=\begin{pmatrix}2&0\\0&1\end{pmatrix},\quad
B=\begin{pmatrix}0&2\\2&0\end{pmatrix},\quad
X=\begin{pmatrix}2&0&0&2\\0&1&2&0\\0&2&2&0\\2&0&0&1\end{pmatrix}.
$$

Hier gilt $(AB)_{12}=4$, aber $(BA)_{12}=2$.
Die beiden Blätter A+B und A−B haben jeweils $c=3/2$, $x=1/2$
und $r=\sqrt{17}/2$. Da $r>c$, verwenden wir beide Male D/r.

$$
P=\frac1{\sqrt{17}}\begin{pmatrix}1&4\\4&-1\end{pmatrix},
\quad N=\frac1{\sqrt{17}}\begin{pmatrix}1&-4\\-4&-1\end{pmatrix}.
$$

Beim Addieren fallen die Vieren weg, beim Subtrahieren die Einsen.
So erhalten wir

$$
S=\frac1{\sqrt{17}}
\begin{pmatrix}1&0&0&4\\0&-1&4&0\\0&4&1&0\\4&0&0&-1\end{pmatrix}.
$$

Zur Kontrolle ergibt die erste Zeile mal die erste Spalte
$(1+16)/17=1$. Die erste Zeile mal die vierte Spalte ergibt
$(4-4)/17=0$. Insgesamt gilt $S^2=I$.

```rust
use smallmatrix4::{block_sign::BlockSign, matrix22generic::Matrix22 as M};

let a = M::diagonal(2.0, 1.0);
let b = M::new(0.0, 2.0, 2.0, 0.0);
let x: M<M<f64>> = M::new(a, b, b, a);
let s = x.block_sign().unwrap();
assert!((s.v12.v12 - 4.0 / 17_f64.sqrt()).abs() < 1e-14);
```

Die erste Auswahl v12 meint den Block oben rechts. Die zweite Auswahl
v12 meint darin die Zahl oben rechts. Die Indizes beginnen hier bei 1.
Die verschachtelten Matrizen erfüllen Ring. Sie erhalten bewusst kein
SvdScalar, denn für eine Matrix ist ihr adjungiertes Produkt im
Allgemeinen kein reelles Vielfaches der Identität.

Der dichte Aufwand pro Baumebene ist proportional zum Quadrat der
jeweiligen Blockgröße pro Knoten. Insgesamt gilt
$T(n)=2T(n/2)+O(n^2)=O(n^2)$. Es gibt keine Konvergenzschleife.
Die Formel ist in exakter Arithmetik exakt. Rust skaliert zunächst
mit dem größten absoluten Eintrag. Nahe null liegende Blatteigenwerte
werden vorsichtshalber abgelehnt. Die Schwelle ist
$64\,\varepsilon\max(1,|c|+r)$ in dieser Skalierung.

## Schritt 4. Was tun ohne diese Symmetrie?

Hier wird die Sprungfunktion von −1 auf +1 durch eine glatte rationale
Funktion ersetzt. Direkt am Sprung ist eine gleichmäßig genaue stetige
Näherung unmöglich. Deshalb muss man wissen, wie weit die Eigenwerte
mindestens von null entfernt sind.

* lower ist eine positive Untergrenze für den kleinsten Eigenwertbetrag.
* upper ist eine Obergrenze für den größten Eigenwertbetrag.
* terms ist die Anzahl der einzelnen Brüche, von 1 bis 32.

Ein Beispiel ohne gleiche Diagonalblöcke ist die folgende 4×4-Matrix.
In jeder Zeile summieren sich die Beträge außerhalb der Diagonale zu 1.
Nach dem Satz von Gershgorin liegt jeder Eigenwert höchstens 1 von
einem der Diagonaleinträge entfernt. Deren Beträge liegen zwischen 2
und 5. Somit sind lower=1 und upper=6 sicher.

```rust
use smallmatrix4::block_sign::rational_sign;

let x = [
    [3.0, 0.5, 0.5, 0.0],
    [0.5, -2.0, 0.0, 0.5],
    [0.5, 0.0, 5.0, 0.5],
    [0.0, 0.5, 0.5, -4.0],
];
let s = rational_sign(&x, 1.0, 6.0, 16).unwrap();
for i in 0..4 {
    for j in 0..4 {
        let v: f64 = (0..4).map(|k| s[i][k] * s[k][j]).sum();
        let target = if i == j { 1.0 } else { 0.0 };
        assert!((v-target).abs() < 1e-12);
    }
}
```

Allgemein setzt man für jede Zeile $r_i=\sum_{j\ne i}|X_{ij}|$.
Man kann $\max_i(|X_{ii}|+r_i)$ als obere und
$\min_i(|X_{ii}|-r_i)$ als untere Schranke verwenden, sofern letztere
positiv ist. Ist sie null oder negativ, liefert dieser einfache Test
keine brauchbare Untergrenze. Die Matrix kann trotzdem invertierbar sein.
Bei einer verschobenen Matrix beziehen sich alle Schranken auf die
Matrix **nach** dem Abziehen der Trennschwelle.

### Was im Rust-Code passiert

1. Setze $Y=X/\mathrm{upper}$ und $\delta=\mathrm{lower}/\mathrm{upper}$.
   Der unterstützte Bereich ist $10^{-4}\le\delta\le1$.
2. Für $m=\mathrm{terms}$ berechnet coefficients die Pole einer
   Zolotarev-Näherung. Verwendet werden
   $c_j=\delta^2\,\mathrm{sc}^2(jK(k)/(2m),k)$ mit
   $k=\sqrt{1-\delta^2}$ und $j=1,\ldots,2m-1$.
   Dabei ist K das vollständige elliptische Integral erster Art und
   sc der Quotient sn/cn der Jacobischen elliptischen Funktionen.
   Die acht festen Landen-Stufen betreffen nur skalare Koeffizienten.
3. Der rationale Ausdruck ist proportional zu
   $y\prod_{j=1}^{m-1}(y^2+c_{2j})/\prod_{j=1}^{m}(y^2+c_{2j-1})$.
   Wir normieren ihn bei 1 auf 1. Das weicht von der optimalen
   Minimax-Skalierung ab. Die Partialbruchzerlegung ergibt
   $\sum_j w_j Y(Y^2+t_j^2 I)^{-1}$ mit $t_j=\sqrt{c_{2j-1}}$.
4. Jeder Summand lässt sich unabhängig auswerten. Die Routine shifted
   löst das Ausgleichsproblem mit übereinander gesetzten Matrizen
   `[Y; t_j I]` und rechter Seite `[I;0]`. Die Normalgleichung lautet
   $(Y^T Y+t_j^2 I)Z=Y^T$. Wegen der Symmetrie ist Z genau der
   gewünschte Bruch. Im Code eliminieren reelle Givens-Rotationen
   die unteren Einträge direkt. So wird das Quadrat von Y vermieden.
5. Das entstandene obere Dreieck wird rekursiv gelöst. Zuerst löst
   backsolve die untere Hälfte, zieht deren Beitrag oben ab und löst
   die obere Hälfte. Abschließend werden die gewichteten Lösungen
   summiert und Rundungsasymmetrien entfernt.

Es gibt keine iterative Nachbesserung des Matrixsignums. Die Anzahl
der QR-Zerlegungen steht vor dem Start fest. Der dichte Rechenaufwand
ist $O(m n^3)$ bei $O(n^2)$ Arbeitsspeicher. Hier wird nur das
Dreieckssystem rekursiv aufgeteilt. Die QR-Elimination bleibt dicht.
Ein Geschwindigkeitsvorteil gegenüber anderen Verfahren ist offen.

### Fehler verstehen

| Rückgabe | Bedeutung und Abhilfe |
|---|---|
| NotSymmetric | Obere und untere Hälfte stimmen beim Transponieren nicht exakt überein. Eingabedaten prüfen. |
| UnsupportedStructure | Ein Knoten hat die falsche Blockform. Bei bekannten Schranken rational_sign verwenden. |
| UnresolvedZero | Null oder numerisch zu nahe an null. Bei einer Spektralteilung eine andere Schwelle wählen. |
| NonFinite | NaN oder Unendlich. Eingabe und Skalierung prüfen. |
| InvalidParameters | Dimension, Termzahl oder Schranken außerhalb des zulässigen Bereichs, eventuell ein Eintrag größer als upper. |

Die rationale Variante prüft die Eigenwertschranken nicht vollständig.
Bei einer falschen Untergrenze kann auch Ok ein ungenaues Ergebnis
enthalten. Insbesondere erkennt sie singuläre Eingaben nicht zuverlässig.
Ein kleines $\|S^2-I\|$ allein beweist die richtige Zuordnung der
Vorzeichen nicht. Auch die Identität würde diesen Test bestehen.
Für eine genauere Prüfung sollten S und X kommutieren und SX positiv
definit sein. Die Tests erzeugen zusätzlich bekannte Eigenrichtungen
und vergleichen das ganze Ergebnis mit der erwarteten Matrix.

## Selbst ausprobieren

Im Projektverzeichnis ausführen:

```sh
cargo test --lib block_sign
cargo test --doc block_sign
cargo test --test block_sign_test -- --nocapture
```

Der letzte Befehl erzeugt für jede Zeile dieselben zehn orthogonalen
Basen mit festem Startwert 42. Die Eigenwertbeträge fallen geometrisch
von 1 bis zur angegebenen Grenze, die Vorzeichen wechseln sich ab.
Die Tabelle zeigt jeweils den größten absoluten Frobeniusfehler
über zehn 32×32-Matrizen in einem Testlauf mit Rust 1.85.1.
Das ist die Wurzel der Summe aller quadrierten Eintragsfehler.

| lower/upper | 12 Terme | 16 Terme | 24 Terme | 32 Terme |
|---|---:|---:|---:|---:|
| 0,1 | 2,92e−13 | 4,97e−15 | 4,88e−15 | 8,59e−15 |
| 0,01 | 6,91e−8 | 9,80e−11 | 5,64e−15 | 2,22e−14 |
| 0,001 | 1,68e−5 | 1,48e−7 | 1,01e−11 | 7,68e−15 |
| 0,0001 | 3,68e−4 | 8,49e−6 | 5,25e−9 | 3,47e−12 |

Bei großer Lücke reichen in diesem Experiment oft 16 Terme.
Nahe der Rundungsgrenze können zusätzliche Terme den Fehler sogar
etwas erhöhen. Die Tabelle ist keine Fehlerschranke für andere Matrizen.

## Zum Weiterlesen

* [Nick Higham: What Is the Matrix Sign Function?](https://nhigham.com/2020/12/15/what-is-the-matrix-sign-function/)
* [Kressner und Šušnjara: Fast computation of spectral projectors of banded matrices](https://sma.epfl.ch/~anchpcommon/publications/sprojector_kressner_susnjara.pdf)
* [Nakatsukasa und Freund: Computing Fundamental Matrix Decompositions Accurately via the Matrix Sign Function in Two Iterations: The Power of Zolotarev’s Functions](https://people.maths.ox.ac.uk/nakatsukasa/publishedpdf/zoloeigsvd.pdf)
