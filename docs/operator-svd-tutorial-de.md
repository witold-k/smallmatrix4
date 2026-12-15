# Die echte Operator-SVD für Oktonionen und die Grenze bei Sedenionen

Was passiert mit der Länge eines Vektors, wenn wir ihn mit einer Matrix
multiplizieren? Bei einer Diagonalmatrix mit den Zahlen 3 und 2 sieht
man es sofort. In der ersten Achsenrichtung wird der Vektor dreimal,
in der zweiten zweimal so lang. Bei einer schief stehenden Ellipse
müssen wir die passenden Achsen zuerst finden. Das leistet die
Singulärwertzerlegung, kurz SVD.

Hier untersuchen wir vier Matrixeinträge, die jeweils acht oder sechzehn
reelle Komponenten haben. Für den Einstieg genügen der Satz des Pythagoras
und die Multiplikation reeller Matrizen. Die schwierigeren Beweise stehen
jeweils nach der zugehörigen Rechnung.

**Die kurze Antwort zur Diagonale.** Wir erlauben zwei beliebige
Sedenionen, einschließlich aller eingebetteten kleineren Zahlen.
Jede davon darf durch gewöhnliche Linksmultiplikation auf eine ganze
Sedenionenkoordinate wirken. Zusammen können sie höchstens sechs
verschiedene Längenfaktoren erzeugen. Eine konkrete 2×2-Matrix braucht
32. Wer nur diese Frage verfolgen möchte, kann nach Abschnitt 1 direkt
zu Abschnitt 6 springen.

| Abschnitt | Frage |
|---|---|
| 1 | Welche Abbildung zerlegen wir, und was darf die Diagonale? |
| 2 | Wie verschwinden drei der vier oktonionischen Richtungen? |
| 3 | Warum zerfällt der Rest in zwei Viererräume? |
| 4 | Wie berechnen wir alle linken und rechten Singulärvektoren? |
| 5 | Wie sieht das an einem durchgerechneten Beispiel aus? |
| 6 | Wie viele Streckungen schafft eine beliebige Sedenionenzahl? |
| 7 | Wann reichen genau zwei Sedenionen auf der Diagonale? |
| 8 | Wie beweisen wir, dass ein Beispiel alle 32 Werte braucht? |
| 9 | Welche Formeln schließt die Galoisgruppe aus? |
| 10 | Welcher Spezialfall lässt sich weiter zerlegen? |
| 11 | Wie prüfe ich die Ergebnisse im Repository? |

## 1. Was genau heißt hier SVD?

### Erst einmal eine gewöhnliche Matrix

Eine reelle Matrix $M$ hat eine Zerlegung

$$
M=U\Sigma V^T.
$$

Wir lesen von rechts nach links. $V^T$ gibt die Koordinaten in einem
neuen orthonormalen Achsensystem an. Die Diagonale $\Sigma$ skaliert
jede Achse mit einer nichtnegativen Zahl. $U$ setzt die Ergebnisse
entlang der Ausgabeachsen zusammen. Orthogonal heißt, dass die Spalten
Länge 1 haben und paarweise senkrecht stehen. Solche Basiswechsel
erhalten Längen und Winkel und dürfen auch spiegeln.

Die Aussage lässt sich für jedes Spaltenpaar $v_i,u_i$ einzeln prüfen:

$$
Mv_i=\sigma_i u_i,\qquad M^T u_i=\sigma_i v_i.
$$

Setzt man die erste Gleichung in die zweite ein, folgt
$M^TMv_i=\sigma_i^2v_i$. Die Eigenwerte der **Gram-Matrix**
$G=M^TM$ sind also die Quadrate der Singulärwerte. Auch bei einer
Nullrichtung gilt diese Rechnung. Wir teilen nirgends durch null.

### Wie aus vier Einträgen eine große reelle Matrix wird

Schreibe $L_a$ für die Anweisung „multipliziere von links mit $a$“.
Die Spalte Nummer $j$ von $L_a$ enthält die Komponenten von $ae_j$.
So entsteht aus einer Zahl eine reelle Matrix. Die Koordinaten beginnen
bei $e_0=1$. Für die Matrix der vier Zahlen gilt dann

$$
A=\begin{pmatrix}a&b\\c&d\end{pmatrix},\qquad
M=\begin{pmatrix}L_a&L_b\\L_c&L_d\end{pmatrix},\qquad
M\binom{x}{y}=\binom{ax+by}{cx+dy}.
$$

| Zahlenart | Reelle Komponenten von $A$ | Eingabedimension von $M$ | Größe von $M$ |
|---|---:|---:|---:|
| Oktonionen | 32 | 16 | 16 × 16 |
| Sedenionen | 64 | 32 | 32 × 32 |

Die [PF-SVD](cayley-dickson-pf-svd22-tutorial-de.md) transformiert die
vier **Einträge**. Hier zerlegen wir die Wirkung auf **alle Eingaben**
$(x,y)$. Der Unterschied liegt in den Klammern. $L_pL_a$ wirkt durch
$p(ax)$, während $L_{pa}$ durch $(pa)x$ wirkt. Diese Ergebnisse können
verschieden sein. Die reellen Operatoren selbst kann man wie gewohnt
assoziativ zusammensetzen.

### Die stärkste zugelassene Variante mit zwei Zahlen

Wir fragen sogar, ob es beliebige reelle orthogonale Matrizen $U,V$ gibt mit

$$
M=U\,\operatorname{diag}(L_{\delta_1},L_{\delta_2})\,V^T.
$$

Beide $\delta_i$ dürfen frei aus der gesamten jeweiligen Algebra
gewählt werden. Die äußeren Faktoren müssen dabei nicht einmal selbst
als 2×2-Matrizen hyperkomplexer Zahlen darstellbar sein. Das macht
die Frage einfacher zu erfüllen. Ein Gegenbeispiel unter dieser
großzügigen Annahme gilt erst recht für stärker eingeschränkte
orthogonale Außenfaktoren.

Diese mittlere Blockmatrix kann selbst noch Drehungen enthalten.
Sie wäre eine kompakte Darstellung der Streckungen. Die klassische
reelle SVD zeigt alle Streckungen einzeln auf einer reellen Diagonale.

Warum reicht es, den mittleren Teil zu untersuchen? Für $M=UDV^T$
gilt $M^TM=V D^T D V^T$. Die äußeren Basiswechsel lassen alle
Eigenwerte und ihre Häufigkeiten unverändert. Für eine Blockdiagonale
fügen sich die beiden Listen von Singulärwerten einfach zusammen.

## 2. Drei Richtungen aus einer Oktonionenmatrix entfernen

Oktonionen haben eine entscheidende Eigenschaft. Für jedes $x$ gilt

$$
|ax|=|a|\,|x|.
$$

Beispielsweise wird durch Multiplikation mit $3e_1+4e_2$ **jeder**
Einheitsvektor fünfmal so lang. Die Richtung der Ausgabe hängt von der
Eingabe ab. Das Längenverhältnis bleibt 5. Folglich ist
$L_a^T L_a=|a|^2 I_8$. Ein einzelner oktonionischer Diagonalblock
liefert achtmal denselben Wert. Zwei liefern höchstens zwei verschiedene.

Zerlege nun $a=r_a\hat a$ mit $r_a=|a|$ und $\hat a=a/r_a$.
Für null wählen wir die Richtung 1, denn die Länge null löscht
ihren Beitrag ohnehin. Ebenso verfahren wir mit $b,c,d$.
Die Multiplikationen mit den vier Einheitsrichtungen heißen
$A_0,B_0,C_0,D_0$. Sie sind orthogonal und ihre Transponierten
entsprechen der Multiplikation mit der konjugierten Richtung.

$$
M=\begin{pmatrix}r_a A_0&r_b B_0\\r_c C_0&r_d D_0\end{pmatrix}.
$$

Zuerst drehen wir jede Ausgabezeile zurück. Mit
$P=\operatorname{diag}(A_0^T,C_0^T)$ folgt

$$
PM=\begin{pmatrix}r_a I&r_b A_0^T B_0\\
                   r_c I&r_d C_0^T D_0\end{pmatrix}.
$$

Jetzt wollen wir oben rechts ebenfalls die Identität. Die inverse
Drehung zu $A_0^TB_0$ ist $B_0^TA_0$. Deshalb wählen wir
$R=\operatorname{diag}(I,B_0^TA_0)$ und erhalten

$$
N=PMR=\begin{pmatrix}r_a I&r_b I\\r_c I&r_d Q\end{pmatrix},
\qquad Q=C_0^TD_0B_0^TA_0.
$$

Oben rechts kürzt sich $A_0^TB_0B_0^TA_0$ zu $I$. Unten rechts
bleibt eine einzige orthogonale 8×8-Matrix übrig. Für den Rückweg
merken wir uns $M=P^T N R^T$.

## 3. Warum gerade zwei Viererräume?

### Was wir erreichen wollen

Wir suchen zwei senkrecht aufeinander stehende vierdimensionale
Teilräume. In jedem soll $Q$ wie eine Drehung um einen festen Winkel
wirken. Der Winkel darf im anderen Teilraum verschieden sein.
Die gleichen Teilräume werden für beide Eingabekoordinaten verwendet.
Die drei Identitätsblöcke in $N$ erhalten sie automatisch.

Der entscheidende Schritt ist, einen Vorzeichenoperator $K$ zu bauen.
Er soll auf dem ersten Teilraum wie $+I$ wirken und auf dem zweiten
wie $-I$. Dann ist das Trennen ganz einfach. Für $x=x_++x_-$ gilt

$$
Kx=x_+-x_-,\qquad x_+=\frac{x+Kx}{2},\qquad x_-=\frac{x-Kx}{2}.
$$

Das ist dieselbe Rechnung wie das Bestimmen zweier Zahlen aus
ihrer Summe und Differenz. Die nächsten Schritte beweisen, dass
die Konstruktion funktioniert.

### 3.1 Vier Richtungen auswählen

Wähle vier orthonormale Oktonionen $f_0,\ldots,f_3$, deren reeller
Spannraum $W$ alle vier Einheitsrichtungen enthält. Dafür zieht
man von jeder neuen Richtung ihre Anteile entlang der bereits
gewählten Achsen ab. Dann normiert man den Rest. Sind die Eingaben
abhängig, ergänzt man mit Koordinatenachsen. Der Code wählt jeweils
den längsten verbleibenden Rest und orthogonalisiert zweimal.

$W$ dient als Hilfsraum für die Konstruktion. Die gesuchten Räume
werden erst die beiden Eigenräume von $K$ sein.

### 3.2 Die Hilfsmatrix Gamma

Für ein Oktonion $x$ führen wir als Rechenhilfe die symmetrische
reelle Matrix

$$
\Gamma(x)=\begin{pmatrix}0&L_x^T\\L_x&0\end{pmatrix}
$$

ein. Aus der Normregel folgt $\Gamma(x)^2=|x|^2I$.
Ersetze $x$ durch $x+y$ und ziehe die beiden bekannten Quadrate ab.
Weil $|x+y|^2-|x|^2-|y|^2=2\langle x,y\rangle$, bleibt

$$
\Gamma(x)\Gamma(y)+\Gamma(y)\Gamma(x)=2\langle x,y\rangle I.
$$

Zwei senkrechte Richtungen dürfen wir also vertauschen, wenn wir
dabei das Vorzeichen wechseln. Zwei gleiche Einheitsrichtungen
nebeneinander ergeben $I$. Diese beiden Regeln genügen für den Beweis.
Sie heißen Clifford-Relationen.

### 3.3 Den Vorzeichenoperator bauen

Setze $F_i=\Gamma(f_i)$ und $B=F_0F_1F_2F_3$.
Ein Produkt einer geraden Anzahl solcher Gamma-Matrizen ist
blockdiagonal. Der obere 8×8-Block von $B$ lautet

$$
K=L_{f_0}^T L_{f_1}L_{f_2}^T L_{f_3}.
$$

Beim Transponieren kehrt sich die Reihenfolge um. Um vier
verschiedene Faktoren zurückzusortieren, brauchen wir $3+2+1=6$
Vertauschungen. Sechs Minuszeichen ergeben plus. Also gilt
$B^T=B$. Weil alle Faktoren orthogonal sind, gilt auch $B^2=I$
und damit $K^T=K$ und $K^2=I$. Jeder Eigenwert erfüllt folglich
$\lambda^2=1$.

Warum verteilen sich die acht Dimensionen genau 4 zu 4?
Multiplizieren mit $F_0$ vertauscht sich mit $B$ unter einem
Minuszeichen, denn $F_0$ muss an drei anderen Faktoren vorbei.
Eine Gamma-Matrix einer Einheitsrichtung senkrecht zu $W$ muss
an vier Faktoren vorbei und liefert ein Pluszeichen. Ihr Produkt mit
$F_0$ ist blockdiagonal, invertierbar und vertauscht sich mit $B$
unter einem Minuszeichen. Sein oberer Block $T$ erfüllt $KT=-TK$.
Also macht $T$ aus jedem Plus-Eigenvektor einen Minus-Eigenvektor
und umgekehrt. Beide Räume sind gleich groß und zusammen achtdimensional.

### 3.4 Warum bleibt Q in diesen Räumen?

$Q$ ist der obere Block von
$\Gamma(\hat c)\Gamma(\hat d)\Gamma(\hat b)\Gamma(\hat a)$.
Jede der vier Richtungen liegt in $W$. Wie bei $F_0$ gibt es
für jede Richtung in $W$ beim Vertauschen mit $B$ ein Minuszeichen,
denn Gamma ist linear. Vier Minuszeichen ergeben plus.
Damit gilt $KQ=QK$. Ist $Kx=x$, folgt $K(Qx)=Qx$.
Dasselbe gilt mit negativem Vorzeichen. Beide Teilräume bleiben
unter $Q$ erhalten.

### 3.5 Warum gibt es pro Raum nur einen Drehwinkel?

Schreibe jede der vier Richtungen als Linearkombination der $f_i$.
Beim Ausmultiplizieren entstehen Produkte von vier $F_i$.
Gleiche Indizes lassen sich durch Vertauschen nebeneinander bringen
und kürzen. Es bleiben nur drei Arten von Termen übrig.

| Nach dem Kürzen | Was geschieht beim Transponieren? |
|---|---|
| Kein Faktor, also $I$ | Bleibt gleich |
| Zwei verschiedene Faktoren $F_iF_j$ | Wechselt das Vorzeichen |
| Vier verschiedene Faktoren, also $\pm B$ | Bleibt gleich |

Im Mittelwert aus Matrix und Transponierter fallen sämtliche
Zweierprodukte weg. Im oberen Block gilt deshalb für zwei reelle
Zahlen $m,n$

$$
\frac{Q+Q^T}{2}=mI+nK.
$$

Auf einem der beiden Räume ist die rechte Seite $tI$ mit
$t=m+n$ oder $t=m-n$. Für jeden Einheitsvektor $x$ in diesem Raum
gilt $\langle x,Qx\rangle=t$. Das ist der Kosinus des Winkels zwischen
$x$ und $Qx$. Er ist also innerhalb des Raums konstant.

Der Code konstruiert $K$ direkt. Selbst wenn die beiden Winkel gleich
oder beinahe gleich sind, muss er keine Differenz von Eigenwerten
als Divisor verwenden.

## 4. Von vier reellen Dimensionen zu einer komplexen Rechnung

Wähle einen Einheitsvektor $x$ im betrachteten Raum. Dazu kann man
die acht Koordinatenachsen mit $(I\pm K)/2$ projizieren und den
längsten Rest normieren. Zerlege $Qx$ in einen parallelen Anteil
und einen senkrechten Rest.

$$
t=\langle x,Qx\rangle,\qquad h=|Qx-tx|=\sqrt{1-t^2}.
$$

Wenn $h>0$, setze $y=(Qx-tx)/h$. Dann ist $Qx=tx+hy$.
Wie bewegt sich $y$? Multipliziere $Q+Q^T=2tI$ mit $Q$.
Es folgt $Q^2=2tQ-I$. Einsetzen liefert

$$
Qy=\frac{Q^2x-tQx}{h}=\frac{tQx-x}{h}=-hx+ty.
$$

In den Achsen $(x,y)$ hat $Q$ also die Matrix

$$
\begin{pmatrix}t&-h\\h&t\end{pmatrix}.
$$

Das ist die Multiplikation mit der komplexen Zahl $z=t+ih$.
Die übrigen zwei Dimensionen im Viererraum bleiben senkrecht zu
dieser Ebene, weil $Q$ orthogonal ist. Dort wiederholen wir den
Schritt. Für $h=0$ gilt im ganzen Teilraum $Q=I$ oder $Q=-I$.
Dann ist jede orthonormale Paarung erlaubt.

Jede der beiden Ebenen im selben Viererraum führt auf dieselbe
komplexe Matrix

$$
H=\begin{pmatrix}r_a&r_b\\r_c&r_d z\end{pmatrix}.
$$

Wir lösen sie nur einmal pro Viererraum. Für den kleinen Kern dienen
die beiden Spalten $X,Y$ zur Berechnung von $p=X^*X$, $q=Y^*Y$,
$w=X^*Y$. Die Determinante von $H^*H-\lambda I$ ergibt
$(p-\lambda)(q-\lambda)-|w|^2=0$. Daher

$$
\sigma_{1,2}^2=\frac{p+q\pm\sqrt{(p-q)^2+4|w|^2}}2.
$$

Für $w\ne0$ multipliziert man die zweite Spalte mit $\bar w/|w|$,
damit das Skalarprodukt reell wird. Eine reelle Drehung um
$\tfrac12\operatorname{atan2}(2|w|,p-q)$ macht die beiden Spalten
orthogonal. Die Phase und die Drehung zusammen liefern die rechte
Basis. Die normierten gedrehten Spalten liefern die linke Basis.
Ist $w=0$, genügen Sortierung und Normierung. Fehlende Richtungen
bei Länge null ergänzt der Kern orthogonal.

### Woher kommen 16 reelle Singulärvektoren?

Ein komplexer Koeffizient $w=u+iv$ steht in einer Ebene für $ux+vy$.
Das gilt für beide Komponenten eines komplexen Singulärvektors.
Ein komplexes Singulärvektorpaar darf auf beiden Seiten gleichzeitig
mit $i$ multipliziert werden. In reellen Koordinaten entspricht das
dem Wechsel von $(x,y)$ zu $(y,-x)$. Beide reellen Vektoren stehen
senkrecht aufeinander, denn $(u,v)\cdot(-v,u)=0$.

| Schritt | Anzahl |
|---|---:|
| Viererräume | 2 |
| Singulärwerte je komplexer 2×2-Matrix | 2 |
| Gleichartige Ebenen je Viererraum | 2 |
| Reelle Richtungen je komplexem Vektor und Ebene | 2 |
| Insgesamt | $2\cdot2\cdot2\cdot2=16$ |

Jeder der vier Werte tritt viermal auf, bei Zusammenfällen entsprechend
häufiger. Bezeichnen $\tilde U,\tilde V$ die so zusammengesetzten
Basen für $N$, dann ist

$$
M=P^T\tilde U\Sigma\tilde V^T R^T
  =(P^T\tilde U)\Sigma(R\tilde V)^T.
$$

Das erklärt den letzten Schritt im Code. Links wird $P^T$ angewandt,
rechts $R$. Danach werden jeweils Wert, linker Vektor und rechter
Vektor gemeinsam sortiert.

## 5. Ein Oktonionenbeispiel zum Nachrechnen

Wir nehmen die Basis der Bibliothek und die Matrix

$$
A=\begin{pmatrix}1&e_1\\e_2&2e_4\end{pmatrix}.
$$

Die vier Längen sind $1,1,1,2$. Unser Restoperator ist
$Q=L_{e_2}^T L_{e_4} L_{e_1}^T$. Für ein imaginäres Basiselement
ist die Transponierte die Multiplikation mit dem negativen Element.
Damit folgt beispielsweise $Qe_0=(-e_2)(e_4(-e_1))=-e_7$.
Mit der [Paarregel aus der Einführung](cayley-dickson-pf-svd22-tutorial-de.md)
erhält man die vollständige Tabelle.

| Eingabe | $e_0$ | $e_1$ | $e_2$ | $e_3$ | $e_4$ | $e_5$ | $e_6$ | $e_7$ |
|---|---|---|---|---|---|---|---|---|
| Ausgabe | $-e_7$ | $-e_6$ | $e_5$ | $-e_4$ | $-e_3$ | $e_2$ | $-e_1$ | $-e_0$ |

Jedes Paar wird mit demselben Vorzeichen hin und zurück vertauscht.
Zum Beispiel hat $(e_0-e_7)/\sqrt2$ Eigenwert $+1$ und
$(e_0+e_7)/\sqrt2$ Eigenwert $-1$. Jedes der vier Paare liefert
je eine Plus- und eine Minusrichtung. In diesem Beispiel sind
$z_+=1$ und $z_-=-1$, bis auf die Benennung der beiden Räume.
Die beiden kleinen Matrizen sind sogar reell.

$$
H_+=\begin{pmatrix}1&1\\1&2\end{pmatrix},\qquad
H_-=\begin{pmatrix}1&1\\1&-2\end{pmatrix}.
$$

Ihre Gram-Matrizen haben beide Spur 7. Nur die Nebendiagonale wechselt.

$$
H_+^TH_+=\begin{pmatrix}2&3\\3&5\end{pmatrix},\qquad
H_-^TH_-=\begin{pmatrix}2&-1\\-1&5\end{pmatrix}.
$$

Die Determinanten sind 1 und 9. Die quadratische Formel liefert für
die **Quadrate** der Singulärwerte $(7\pm\sqrt{45})/2$ und
$(7\pm\sqrt{13})/2$. Nach dem Wurzelziehen und Sortieren erhalten wir

| Singulärwert | Anzahl |
|---:|---:|
| 2,618034 | 4 |
| 2,302776 | 4 |
| 1,302776 | 4 |
| 0,381966 | 4 |

Eine Probe für die Richtungen gelingt ebenfalls von Hand. Wähle
$x=(e_0-e_7)/\sqrt2$ und $\varphi=(1+\sqrt5)/2$. Der Vektor
$(1,\varphi)^T$ ist Eigenvektor von $H_+$ zum positiven Eigenwert
$1+\varphi$. Er ist damit in diesem Fall gleichzeitig linke und
rechte Singulärrichtung. Setze $k=\sqrt{1+\varphi^2}$. Für $N$
ist das normierte Paar auf beiden Seiten $(x,\varphi x)^T/k$.
Der Rückweg aus Abschnitt 4 gibt für die ursprüngliche Matrix

$$
v=\frac1k\binom{x}{(-e_1)(\varphi x)},\qquad
u=\frac1k\binom{x}{e_2(\varphi x)}.
$$

Einsetzen in $Mv$ ergibt oben $(1+\varphi)x/k$. Unten benutzen
wir $Qx=x$, also $e_4((-e_1)x)=e_2x$. Damit ergibt sich
$(1+2\varphi)e_2x/k$. Wegen $1+2\varphi=(1+\varphi)\varphi$
ist das genau $Mv=(1+\varphi)u$. Die Klammern bleiben erhalten.

Die Summe der 16 quadrierten Werte ist $4(7+7)=56$.
Auch die vier Blöcke von $M$ liefern zusammen
$8(1^2+1^2+1^2+2^2)=56$. Die vier verschiedenen Werte zeigen
bereits, weshalb zwei gewöhnliche Oktonionen auf der Diagonale
hier zu wenig sind.

## 6. Was kann ein beliebiges Sedenion auf der Diagonale?

Eine Sedenionenzahl $\delta=(a,b)$ besteht aus zwei **beliebigen**
Oktonionen. Beide dürfen Realteile haben. Ein eingebettetes Oktonion
ist der Fall $b=0$. Quaternionen, komplexe und reelle Zahlen sind
damit ebenfalls erlaubt. Mit $x=(u,v)$ definiert die Bibliothek

$$
L_\delta(u,v)=(au-\bar v b,\; va+b\bar u).
$$

Wir fragen nach den 16 Singulärwerten dieser einen reellen
16×16-Matrix. Definiere zwei nichtnegative Größen

$$
r=|a|^2+|b|^2,\qquad d=|ab-ba|.
$$

$r$ ist die quadrierte Länge des Sedenions. $d$ misst, wie stark sich
die beiden Produkte der Oktonionen beim Vertauschen unterscheiden.
Es gilt $d\le 2|a||b|\le r$.

**Das Ergebnis für einen einzigen Diagonaleintrag** lautet

| Eigenwert von $L_\delta^TL_\delta$ | Singulärwert | Häufigkeit |
|---|---|---:|
| $r-d$ | $\sqrt{r-d}$ | 4 |
| $r$ | $\sqrt r$ | 8 |
| $r+d$ | $\sqrt{r+d}$ | 4 |

Wenn $d=0$, fallen alle 16 Werte zusammen. Für $d=r>0$ gibt
es vier Nullrichtungen. Für die Nullzahl sind alle 16 Werte null.
Der Satz über einen einzelnen Multiplikator ist aus der Literatur
bekannt. Unten folgt die Rechnung in unserer unnormierten Konvention.

### 6.1 Der kurze Beweis, der bereits für das Gegenbeispiel genügt

Die Transponierte der Linksmultiplikation ist $L_{\bar\delta}$.
Eine Möglichkeit, das zu sehen, ist die Zerlegung in reelle
Basiskoeffizienten. Jede imaginäre Basisaktion ist eine orthogonale
vorzeichenbehaftete Permutation mit Quadrat $-I$. Ihre Transponierte
ist deshalb ihr Negatives. Beim Transponieren wechseln genau die
imaginären Koeffizienten ihr Vorzeichen. Dies wurde in Abschnitt 4
der [Cayley-Dickson-Einführung](cayley-dickson-pf-svd22-tutorial-de.md)
hergeleitet.

Im Raum der reellen Linearkombinationen von $1$ und $\delta$ dürfen
wir wie bei komplexen Zahlen rechnen. Denn für den rein imaginären
Anteil $w$ gilt $w^2=-|w|^2$, und jedes Element dort hat die Form
$s+tw$ mit reellen $s,t$. Insbesondere

$$
L_{\bar\delta}L_\delta(1)=r\,1,\qquad
L_{\bar\delta}L_\delta(\delta)=r\,\delta.
$$

Ist $\delta$ nicht reell, sind das zwei unabhängige Richtungen mit
derselben Streckung. Ist es reell, haben alle Richtungen dieselbe
Streckung. Schon das verbietet eine vollständig einfache Liste mit
32 verschiedenen Werten für zwei solche Diagonalblöcke.

### 6.2 Die genaue Rechnung für die Häufigkeiten 4, 8, 4

Für drei Oktonionen bezeichnet

$$
[p,q,s]=(pq)s-p(qs)
$$

den **Assoziator**. Er misst die Auswirkung des Umklammerns. Bei
Oktonionen kehrt er sein Vorzeichen um, wenn man zwei Argumente
vertauscht. Das folgt durch Ausmultiplizieren aus der Alternativität,
etwa aus $[p+q,p+q,s]=0$. Ein reelles Argument lässt ihn verschwinden.

Setze $(p,q)=L_\delta(u,v)$. Die konjugierte Sedenionenzahl ist
$(\bar a,-b)$. Zweimaliges Anwenden der Paarregel ergibt im ersten
Ausgabefeld

$$
\begin{aligned}
\bar a p+\bar q b
 &=\bar a(au)-\bar a(\bar v b)+(\bar a\bar v)b+(u\bar b)b\\
 &= r u + [\bar a,\bar v,b]=r u+[a,v,b].
\end{aligned}
$$

Im zweiten Ausgabefeld erhalten wir

$$
\begin{aligned}
q\bar a-b\bar p
 &=(va)\bar a+(b\bar u)\bar a-b(\bar u\bar a)+b(\bar b v)\\
 &=r v+[b,\bar u,\bar a]=r v-[a,u,b].
\end{aligned}
$$

Hier verwenden wir die inverse Wirkung konjugierter Oktonionen und
die Tatsache, dass Konjugieren eines einzelnen Assoziatorarguments
sein Vorzeichen umkehrt. Mit $T(w)=[a,w,b]$ haben wir also

$$
L_\delta^TL_\delta=
r I_{16}+\begin{pmatrix}0&T\\-T&0\end{pmatrix}.
$$

### 6.3 Wo die acht gleichen Werte herkommen

Zwei Oktonionen $a,b$ liegen zusammen in einer Kopie der Quaternionen
$H$. Bei unabhängigen Imaginärteilen erhält man die Basis aus 1,
zwei orthonormalisierten imaginären Richtungen und deren Produkt.
Sind die Imaginärteile abhängig, kann man die fehlenden Richtungen
ergänzen. Für $w\in H$ ist $[a,w,b]=0$, weil die Quaternionen
assoziativ sind. Also ist $T$ auf $H$ null.

Damit wirken die beiden Kopien von $H$ im Eingabepaar $(u,v)$
wie acht Richtungen mit Gram-Eigenwert $r$.

### 6.4 Die übrigen acht Richtungen

Wähle eine imaginäre Einheit senkrecht zu $H$. In diesem angepassten
Quaternionenrahmen kann man die Oktonionen wieder als Cayley-Dickson-Paare
schreiben. Dabei sind $a,b$ die Paare $(a,0),(b,0)$ und ein Vektor
aus dem senkrechten Ergänzungsraum $H^\perp$ hat die Form $(0,w)$
mit $w\in H$. Die Existenz dieser angepassten Verdopplung ist die
hier benutzte Struktureigenschaft der Oktonionen. Siehe die Literatur
am Ende, insbesondere Abschnitt 2.16 und Satz 7.2.

Die Paarregel liefert für die beiden Klammerungen

$$
\begin{aligned}
(a(0,w))b&=(0,(wa)\bar b),\\
a((0,w)b)&=(0,(w\bar b)a).
\end{aligned}
$$

In $H$ dürfen wir umklammern. Die Differenz ist
$(0,w(a\bar b-\bar b a))=(0,w(ba-ab))$.
Der Faktor $ba-ab$ ist rein imaginär und hat Länge $d$. Sein
Quadrat ist $-d^2$. Auf $H^\perp$ gilt somit $T^2=-d^2 I$.

Betrachte auf den zwei verbleibenden Viererräumen die Korrektur

$$
B=\begin{pmatrix}0&T\\-T&0\end{pmatrix}.
$$

Sie ist symmetrisch, weil sie die Differenz zweier symmetrischer
Matrizen ist. Ihr Quadrat ist $d^2I$ und ihre Spur ist null.
Für $d>0$ sind ihre Eigenwerte deshalb $+d$ und $-d$,
je viermal. Für $d=0$ verschwindet sie. Addiert man wieder $rI$,
folgt die Tabelle aus Abschnitt 6.

### 6.5 Beispiel mit Nullteiler

Für $\delta=(e_1,e_2)$ gilt $r=2$ und
$d=|e_1e_2-e_2e_1|=2$. Die Streckungen sind daher viermal 0,
achtmal $\sqrt2$ und viermal 2. Selbst eine Zahl mit vier
Nullrichtungen lässt also keineswegs 16 frei wählbare Streckungen zu.
Die Kontrolle der Quadratsumme ergibt
$4\cdot0+8\cdot2+4\cdot4=32=16r$.

## 7. Wann reichen zwei Sedenionen tatsächlich aus?

Die vorige Rechnung gibt sogar einen vollständigen Test, wenn die
äußeren Faktoren beliebige reelle orthogonale Matrizen sein dürfen.

**Notwendig.** Die 32 quadrierten Singulärwerte müssen sich, mit
Wiederholungen, in zwei Listen zerlegen lassen. Jede Liste muss
für geeignete $0\le d\le r$ die Form

$$
(\underbrace{r-d,\ldots,r-d}_{4},
 \underbrace{r,\ldots,r}_{8},
 \underbrace{r+d,\ldots,r+d}_{4})
$$

haben. Die beiden Listen können verschiedene $r,d$ besitzen.
In jeder Liste liegen die drei **Quadrate** in gleichen Abständen.
Bloß sechs verschiedene Werte zu zählen reicht daher noch nicht.

**Hinreichend.** Jede solche Liste ist erreichbar. Wähle zwei
senkrechte imaginäre Quaternioneneinheiten $i,j$ und setze

$$
s=\frac{\sqrt{r+d}+\sqrt{r-d}}2,\qquad
t=\frac{\sqrt{r+d}-\sqrt{r-d}}2,\qquad
\delta=(si,tj).
$$

Denn $s^2+t^2=r$ und $2st=d$. Wegen $ij=-ji$ ist der Betrag
des Kommutators genau $2st$. Abschnitt 6 liefert die gewünschte
Liste. Wiederhole die Konstruktion für die zweite Hälfte.

Warum genügt die Gleichheit der Listen? Sei $D$ die so konstruierte
Blockdiagonale. Schreibe zwei gewöhnliche reelle SVDs mit identisch
sortierten Werten als $M=U_M\Sigma V_M^T$ und $D=U_D\Sigma V_D^T$.
Dann gilt durch Einsetzen

$$
M=(U_M U_D^T)\,D\,(V_M V_D^T)^T.
$$

Beide äußeren Faktoren sind orthogonal. Damit ist das Kriterium in
beiden Richtungen bewiesen. Das ist ein Existenztest. Wer das Spektrum
erst berechnen muss, bekommt daraus allein noch keinen schnelleren Solver.

**Beispiel mit sechs verschiedenen Werten.** Wählt man
$\delta_1=(2i,j)$ und $\delta_2=(5i,j)$, erhält man die
Quadratlisten $(1,5,9)$ und $(16,26,36)$, jeweils mit Gewichten
$(4,8,4)$. Die Schranke sechs ist also erreichbar.

Auch gewöhnliche Rechtsmultiplikation hilft hier nicht. Mit der
orthogonalen Konjugation $J(x)=\bar x$ ist $R_\delta=J L_{\bar\delta}J$.
Sie hat dieselben Streckungen. Eine beliebige reell-lineare Abbildung
pro Block wäre eine andere Fragestellung. Sie hat viel mehr Freiheitsgrade
als ein einzelner Sedenionenfaktor.

## 8. Eine Matrix, die alle 32 Streckungen braucht

Verwende jetzt die Sedenionenbasis der Bibliothek mit den Indizes
0 bis 15. In jedem Eintrag sind nur zwei Komponenten ungleich null.

$$
A=\begin{pmatrix}
2e_2+2e_{14}&2e_8+2e_{12}\\
2e_1+e_8&3e_4+e_{12}
\end{pmatrix}.
$$

### 8.1 Die reelle Matrix ohne Rätsel aufbauen

Spalte $j$ für $0\le j<16$ entsteht aus der Eingabe $(e_j,0)$.
Sie ist das gestapelte Paar $(ae_j,ce_j)$. Spalte $16+j$ kommt
von $(0,e_j)$ und ist $(be_j,de_j)$. Insbesondere ist Spalte 0
einfach $(a,c)$, Spalte 16 ist $(b,d)$. Jedes Basisprodukt ist ein
Basiselement mit Vorzeichen. Deshalb sind alle Einträge ganzzahlig.

Eine erste Kontrolle ergibt sich ohne große Matrixrechnung. Die
vier quadrierten Längen betragen 8, 8, 5 und 10. Die Multiplikation
von rechts mit einem Basiselement vertauscht Koordinaten und wechselt
eventuell Vorzeichen. Daher ist die Summe der quadrierten Spaltenlängen

$$
\operatorname{tr}(G)=16(8+8+5+10)=496,\qquad G=M^TM.
$$

Exakte Rechnung liefert auch $\det M=11267997696000$. Somit ist kein
Singulärwert null. Verschiedenheit ist eine weitere Frage. Zwei eng
benachbarte Gleitkommazahlen allein wären dafür kein Beweis.

### 8.2 Der Beweis ohne Galoistheorie

Nimm den ersten reellen Koordinatenvektor $v$ und bilde die Liste

$$
v,\ Gv,\ G^2v,\ \ldots,\ G^{31}v.
$$

Warum hilft diese Liste? Angenommen, $G$ hätte nur drei verschiedene
Eigenwerte. Zerlege $v$ orthogonal in die drei zugehörigen Anteile
$v_1,v_2,v_3$. Selbst wenn ein Eigenraum viele Dimensionen hat,
besitzt der feste Vektor dort nur **einen** Projektionsvektor.
Für alle $k$ gilt

$$
G^k v=\lambda_1^k v_1+\lambda_2^k v_2+\lambda_3^k v_3.
$$

Sämtliche Vektoren der Liste lägen also in einem höchstens
dreidimensionalen Raum. Dasselbe Argument gilt für jede Anzahl $m$
verschiedener Eigenwerte. Die Liste kann höchstens Rang $m$ haben.

Der [Rust-Test](../tests/sedenion_operator_spectrum_test.rs) prüft
den Rang der 32 Vektoren durch Gauß-Elimination mit Resten modulo 107.
Er schreibt die Vektoren als Zeilen. Transponieren ändert den Rang nicht.
Rechnen modulo 107 heißt zum Beispiel, dass 110 wie 3 behandelt wird.
Das hält die Zahlen klein. Weil 107 prim ist, kann man mit allen
Resten außer null wie in einem Körper rechnen.

Das Ergebnis ist Rang 32. Die Determinante der ganzzahligen Liste
ist also bereits modulo 107 ungleich null. Wäre sie als ganze Zahl
null, wäre auch ihr Rest null. Folglich sind die Vektoren auch über
den reellen Zahlen unabhängig. Also hat $G$ mindestens 32 verschiedene
Eigenwerte. Mehr passen nicht in eine 32×32-Matrix.

Da $G$ positiv definit ist und die Quadratwurzel auf positiven Zahlen
streng wächst, hat $M$ genau **32 verschiedene Singulärwerte**.

Die Antwort auf die Diagonalfrage ist jetzt unabhängig von jeder
Frage nach einer Lösungsformel. Zwei Sedenionen können höchstens
sechs verschiedene Werte erzeugen. Das Beispiel verlangt 32.
Dieser Widerspruch bleibt selbst dann bestehen, wenn man beliebige
Spezialfunktionen zur Berechnung zulässt.

## 9. Ein zweites Hindernis betrifft die erlaubten Rechenoperationen

Angenommen, wir akzeptieren 32 einzelne reelle Diagonalwerte.
Dann existiert immer eine gewöhnliche reelle SVD. Können wir die Werte
für alle Eingaben durch Grundrechenarten und endlich viele Wurzeln
berechnen? Für die gerade betrachtete Matrix ist die Antwort nein.

Dieser Abschnitt kann übersprungen werden, wenn es nur um die
Darstellbarkeit mit zwei Diagonalskalaren geht.

### 9.1 Warum Grad 32 allein nichts beweist

Die Zahlen $\sigma_i^2$ sind die Nullstellen des Polynoms
$f(X)=\det(XI-G)$. Sein Grad ist 32. Aber auch $X^{32}-2$ hat Grad 32,
und seine positive reelle Nullstelle lässt sich direkt als Wurzel
schreiben. Wir brauchen eine genauere Eigenschaft unseres Polynoms.

Die Galoisgruppe beschreibt, welche Vertauschungen der Nullstellen
alle algebraischen Beziehungen über den rationalen Zahlen erhalten.
Eine Permutation wird in Zyklen zerlegt. Ein Zweierzyklus vertauscht
zwei Elemente. Ein Dreierzyklus schickt das erste zum zweiten, das
zweite zum dritten und das dritte zurück zum ersten.

### 9.2 Was der Rust-Test berechnet

Der [Rust-Test](../tests/sedenion_operator_spectrum_test.rs) baut
$M$ mit der ganzzahligen Basisregel auf. Statt alle großen
Koeffizienten von $f$ auszurechnen, berechnet der Test das
charakteristische Polynom direkt modulo jeder der drei Primzahlen.
Das ist exakt dieselbe Reduktion, denn die Determinante besteht
nur aus Summen und Produkten.

Zunächst wird $G$ durch Ähnlichkeitstransformationen über dem
jeweiligen endlichen Körper in obere Hessenbergform gebracht:
Unterhalb der ersten Nebendiagonale stehen dann Nullen. Jede
Zeilenoperation wird durch die passende inverse Spaltenoperation
ergänzt, damit das charakteristische Polynom erhalten bleibt.
Aus den führenden Hauptblöcken dieser Form lässt sich das Polynom
durch eine Rekursion berechnen, ohne durch den Polynomgrad
teilen zu müssen. Das ist bei der Primzahl 23 wichtig.

Der Test kontrolliert anschließend mit dem euklidischen Algorithmus,
dass $f$ und seine Ableitung keinen gemeinsamen Faktor positiven
Grades haben. Das reduzierte Polynom besitzt dann keine mehrfachen
irreduziblen Faktoren. Die Faktorgrade erhält der Test direkt,
ohne alle Faktoren einzeln ausschreiben zu müssen.

Über dem Körper mit $p$ Elementen gilt: Das Polynom $X^{p^k}-X$
enthält genau die normierten irreduziblen Polynome, deren Grade
Teiler von $k$ sind, jeweils einmal. Deshalb zählt

$$
g_k=\deg\gcd(f,X^{p^k}-X)
$$

die Summe der Grade aller solchen Faktoren von $f$. Wenn $n_d$
die Anzahl der Faktoren vom Grad $d$ bezeichnet, folgt

$$
n_k=\frac{g_k-\sum_{d\mid k,\ d<k}d\,n_d}{k}.
$$

Zum Beispiel zählt $g_1$ alle linearen Faktoren. $g_2$ zählt
zusätzlich die quadratischen Faktoren. Nachdem man den Beitrag
der linearen abgezogen hat, teilt man durch zwei. Mit $k=1,\ldots,32$
bestimmt man alle Faktorgrade. Die Potenzen werden jeweils modulo
$f$ berechnet und bleiben klein. Die
[Implementierung](../tests/support/modular_polynomial.rs) verwendet
nur Ganzzahloperationen und prüft am Ende, dass die Summe der
Faktorgrade genau 32 beträgt.

| Primzahl | Faktorgrade | Folgerung |
|---:|---|---|
| 107 | 32 | Das normierte ganzzahlige Polynom ist schon über den rationalen Zahlen irreduzibel. |
| 37 | 1, 31 | Eine erlaubte Vertauschung lässt eine Nullstelle fest und bewegt die übrigen 31 in einem Zyklus. |
| 23 | 2, 13, 17 | Eine erlaubte Vertauschung besteht aus drei disjunkten Zyklen dieser Längen. |

Für die erste Zeile benutzen wir, dass eine echte rationale
Faktorisierung des normierten ganzzahligen Polynoms auch eine
Faktorisierung in normierte ganzzahlige Polynome ergäbe. Ihre Grade
blieben beim Reduzieren erhalten. Die beiden weiteren Folgerungen
benutzen den unten verlinkten Satz von Dedekind. Er verbindet bei
quadratfreier Reduktion die Faktorgrade mit den Zykluslängen.

### 9.3 Warum daraus alle Vertauschungen folgen

1. **Transitivität.** Aus der Irreduzibilität folgt, dass die Gruppe
   jede einzelne Nullstelle zu jeder anderen bewegen kann.
2. **Doppelte Transitivität.** Der 31-Zyklus kann bei festgehaltener
   erster Nullstelle jede der übrigen 31 zu jeder anderen bewegen.
   Durch Umbenennen mittels Schritt 1 funktioniert das für jeden
   festgehaltenen Punkt. Also kann jedes geordnete Paar verschiedener
   Punkte zu jedem anderen solchen Paar bewegt werden.
3. **Eine einzelne Vertauschung.** Wende die Permutation aus der
   letzten Tabellenzeile $13\cdot17=221$ Mal an. Der 13-Zyklus
   und der 17-Zyklus stehen wieder am Anfang. Der Zweierzyklus bleibt
   wegen der ungeraden Zahl von Schritten eine Vertauschung.
4. **Alle Vertauschungen.** Durch Schritt 2 kann man die beiden
   vertauschten Punkte beliebig umbenennen. Damit enthält die Gruppe
   jede einzelne Vertauschung. Diese erzeugen alle Permutationen.

Die Galoisgruppe ist also die volle symmetrische Gruppe $S_{32}$.
Der hier benutzte Hauptsatz zur Lösbarkeit durch Radikale besagt,
dass eine Formel durch Radikale eine auflösbare Galoisgruppe
voraussetzt. $S_n$ ist für $n\ge5$ nicht auflösbar. Damit kann man
nicht alle Nullstellen dieses Polynoms durch rationale Grundrechenarten
und Wurzeln ausdrücken. Gäbe es solche Formeln für alle Singulärwerte,
müsste man sie nur quadrieren, um alle Nullstellen zu erhalten.

Diese Aussage gilt für die angegebenen Rechenoperationen. Sie trifft
keine pauschale Aussage über jede Kombination aus Arkusfunktionen
und anderen Spezialfunktionen. Sie schließt auch keine numerische
Berechnung mit vorgegebener Genauigkeit aus.

## 10. Ein Spezialfall, der wirklich rekursiv funktioniert

Sind alle Einträge als $(a,0)$ eingebettete Oktonionen, dann gilt

$$
(a,0)(x,y)=(ax,ya).
$$

Die erste Hälfte hängt ausschließlich von $x$ ab, die zweite
ausschließlich von $y$. Gruppiere die Koordinaten der beiden
Sedenionen wie folgt um.

```text
vorher     x1  y1  x2  y2
nachher    x1  x2  y1  y2
```

Jeder Buchstabe steht für acht reelle Koordinaten. Dieselbe
Umordnung erfolgt am Ausgang. Sei $B$ die 2×2-Matrix der eingebetteten
Oktonionen und $J$ die komponentenweise Konjugation zweier Oktonionen.
Weil $ya=\overline{\bar a\bar y}$, ergeben sich in der neuen Reihenfolge
zwei voneinander unabhängige Blöcke

$$
\operatorname{diag}\bigl(M(B),\,J M(\bar B) J\bigr).
$$

Hier wird $B$ nur eintragsweise konjugiert, ohne Transposition.
Die beiden Blöcke können mit der Oktonionen-SVD zerlegt werden.
Beim zweiten Block wendet man $J$ auf beide Singulärvektorbasen an.
Danach setzt man die Basen blockweise zusammen, macht die Umordnung
rückgängig und sortiert die Tripel. Das sind zwei Oktonionenprobleme
und damit vier komplexe 2×2-SVDs. Der Rust-Test kontrolliert die
Blockgleichung an der Matrix aus Abschnitt 5.

Bei einer allgemeinen Zahl $(a,b)$ koppeln die Terme $-\bar y b$
und $b\bar x$ die beiden Hälften. Abschnitt 8 zeigt, dass sich diese
Kopplung im Allgemeinen nicht durch orthogonale Basiswechsel in
zwei unabhängige Oktonionenoperatoren verwandeln lässt. Sonst
müssten deren vierfache Wiederholungen im Gesamtspektrum erhalten bleiben.

## 11. Rechnen, prüfen und weiterlesen

### Welche Funktion beantwortet welche Frage?

| Frage | Einstieg im Repository |
|---|---|
| Wie wirkt die Oktonionenmatrix auf alle reellen Koordinaten? | [real_operator()](../src/octonion_operator_svd.rs) |
| Welche vier Werte treten mit jeweils vier Kopien auf? | [operator_singular_values()](../src/octonion_operator.rs) |
| Wie bekomme ich auch beide Basen? | [operator_svd() und reconstruct()](../src/octonion_operator_svd.rs) |
| Wie teste ich die beiden Vektorgleichungen? | [Oktonionen-Integrationstest](../tests/octonion_operator_svd_test.rs) |
| Wie prüfe ich die 32 unabhängigen Richtungen? | [Sedenionen-Integrationstest](../tests/sedenion_operator_spectrum_test.rs) |
| Wie reproduziere ich die Primzahlrechnung? | [Rust-Test exact_galois_certificate](../tests/sedenion_operator_spectrum_test.rs) |

### Das Oktonionenbeispiel in Rust

```rust
use smallmatrix4::{octonion::Octonion as O, pf_svd22::OctonionMatrix22};

let e = |i: usize| O::from_components(core::array::from_fn(
    |j| if i == j { 1.0 } else { 0.0 }
));
let a = OctonionMatrix22::new([[e(0), e(1)], [e(2), e(4).scale(2.0)]]);
let svd = a.operator_svd().expect("geprüfte Operator-SVD");
for block in svd.singular_values.chunks_exact(4) {
    println!("{:.6} (viermal)", block[0]);
}
let original = a.real_operator();
let back = svd.reconstruct();
for (x, y) in original.iter().flatten().zip(back.iter().flatten()) {
    assert!((x - y).abs() < 1e-12);
}
```

Die linke Richtung zum Index $k$ ist Spalte $k$ von `svd.u`.
Die rechte ist Zeile $k$ von `svd.vt`, weil dort bereits die
Transponierte gespeichert ist. Bei mehrfach vorkommenden Werten
können sich die konkreten Achsen innerhalb des zugehörigen Raums
unterscheiden. Deshalb prüft man die Gleichungen und die
Orthogonalität statt einzelne Koordinaten mit einem Referenzvektor
zu vergleichen.

Der Code skaliert die Eingabe, überprüft die Rekonstruktion sowie
beide Basen und gibt bei fehlgeschlagenen Prüfungen `None` zurück.
Sehr kleine Singulärwerte können durch die Toleranz des komplexen
Kerns zu null werden. Das [englische Implementierungsdokument](octonion-operator-svd.md)
enthält die genauen Schwellenwerte.

### Die Prüfungen starten

Im Projektverzeichnis mit installierter Rust-Werkzeugkette ausführen.
Die Tests benötigen keine zusätzlichen Bibliotheken oder Skriptsprachen.

```bash
cargo test --test octonion_operator_svd_test
cargo test --test sedenion_operator_spectrum_test
cargo test --test sedenion_operator_spectrum_test exact_galois_certificate -- --nocapture
```

Der letzte Befehl gibt die drei zertifizierten Gradlisten aus.

```text
mod 107 irreducible degrees [32]
mod 37 irreducible degrees [1, 31]
mod 23 irreducible degrees [2, 13, 17]
```

Die übrigen Tests prüfen die ganzzahlige Darstellung gegen die
Sedenionenarithmetik der Bibliothek, den Determinantenwert und
die 32 unabhängigen Richtungen, die Blockgleichung im eingebetteten
Oktonionenfall sowie die Spektralformel eines einzelnen
Sedenions anhand exakter Gram-Identitäten.

Der allgemeine numerische 32×32-SVD-Solver und eine rein algebraische
Dreifaktorzerlegung mit fest vorgeschriebener Klammerung sind separate
Fragen. Die hier bewiesene Schranke bezieht sich auf die Gleichheit
von Operatoren mit orthogonalen Außenfaktoren.

### Quellen und weiterführende Notizen

- [Biss, Christensen, Dugger und Isaksen, Eigentheory of Cayley-Dickson algebras](https://arxiv.org/abs/0905.2987),
  insbesondere Abschnitte 2.16 und 7 sowie Proposition 3.10.
  Die Autoren normieren den Gram-Operator eines von null verschiedenen
  Elements durch seine quadrierte Länge. In Abschnitt 6 dieses Textes
  verwenden wir den unnormierten Operator.
- [Keith Conrad, Galois groups over Q and factorizations mod p](https://kconrad.math.uconn.edu/blurbs/gradnumthy/galois-Q-factor-mod-p.pdf)
  zum Satz von Dedekind und der Auswertung von Zyklentypen.
- [Die vier Oktonionenwerte direkt berechnen](octonion-operator-spectrum.md)
  und [exakte Sedenionen-Untersuchung](sedenion-operator-spectrum.md)
  für die kompakteren englischen Herleitungen im Repository.
