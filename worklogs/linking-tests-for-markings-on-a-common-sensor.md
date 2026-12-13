# Linking tests for preserving markings on one common sensor

Let $\lambda=f_1+f_2$ be the sensor's two-edge circle with endpoints $v,s$. A first visit from the inside crosses $f_1$ first and $f_2$ second. Number the two triangles at that visit's printer $W_i$. They have one germ on each of the two rails. A one-bank transport across this visit also supplies two lower pillow triangles with the new payload bridge centre $c_i$. Each gives a repair germ $R_i$ on its corresponding rail. Replacing the original head and first visit by a private printer keeps the angular slot on each rail. For a polygon of length greater than five, refan the two cones over the first five consecutive equatorial triangles. The parameter polygon has seven boundary edges, two incident to the original centre. Its three separate parameter occurrences of $v$ lie on its boundary. The new private centre belongs to the triangles of the printed head and first visit; the original centre still cones the remaining part of the polygon. A length-five cap can itself provide the printer. [One-sided transport](one-sided-transport-across-a-common-source-sensor.md) · [Native refanning](verify_target_transport_of_the_connector_bridge.py)

One visit gives a reason to distinguish ordinary homology from a collar carrying a numerical register. A little meridian $\mu$ at an interior point of $f_1$ links $\lambda$ once modulo two. It links a private payload bigon supported on two $vc_i$ edges zero times. If the repaired centre subcomplex contains both and identifies their classes, its complement cannot contain this particular $\mu$. Evaluation of mod-two linking against a disjoint cycle is a homomorphism on the first homology of the centre subcomplex. This test concerns a whole meridian. An open fan of numerical germs may still lie in a single sector of its transverse circle.

## A difference of daughters with a linked readout

Apply a native $0$–$2$ move around $f_1$ on the two faces with tips $W_a,W_b$. It creates the edge $W_aW_b$ and replaces $f_1$ by distinct $vs$ daughters $d,d'$. Suppose the decoder retains the circuit $L=q,W_a,W_b,q$ using its two old $q$ edges. In the local pillow the two copies of $vsW_a$ form a two-triangle disk spanning $\beta=d+d'$. Its apex $W_a$ is interior to the disk. On the link of $W_a$ the boundary of the pillow cuts off a two-triangle sector containing the germ towards $W_b$. The old $qW_a$ germ lies on the other side. Smoothing $L$ at $W_a$ therefore gives one transverse intersection with the disk. Equivalently,
$$
                         \operatorname{lk}_2(\beta,L)=1 .
$$
The corresponding disk through $W_b$ gives the same parity. This prohibits even a nonlocal spanning surface for $\beta$ disjoint from the entire marked circuit.

More generally take disjoint pairs of printers and perform these moves at noninterleaving cut positions on the original rail. Suppose one common outside daughter $d_0$ and separate inside daughters $d_i$ remain, as for consecutive pairs. For $\beta_i=d_i+d_0$ and $L_i$ the corresponding readout, the calculation gives $\operatorname{lk}_2(\beta_i,L_j)=[i=j]$. No other pair's marked vertices belong to the two-triangle disk. The other pair pillows do not subdivide its interior. The differences are linearly independent in every centre subcomplex which contains them and is disjoint from the $L_j$.

There is a version which uses only raw cap-gap loops before any proposed repair. Suppose an ordinary sensor visit of a long cap with centre $H$ crosses $d_i$ and $f_2$. Require that its two equatorial triangles $Hvs$ use the same true $Hs$ edge and that $H,v,s$ are different from all the marked vertices $q,W_a,W_b$. Their boundary identifies its two-edge $Hv$ gap loop $\delta_i$ with $d_i+f_2$ in the complement of the marked circuits. Assume the two gap edges are in the proposed raw centre complex. If $k$ inside daughters are witnessed this way, restrict the linking coordinates to the corresponding $k$ circuits. The rows for the gap loops are $e_i+w$, where $e_i$ is the $i$th unit vector and $w$ is the common linking vector of $d_0+f_2$. Their rank is at least $k-1$. A further ordinary gap visit on $d_0$ would supply $w$ and give rank $k$. These are lower bounds for the first Betti number of **any enlargement of that raw centre complex disjoint from the marked circuits**. They do not apply after removing gap edges from the centre side or changing the readout.

## Characteristic angular words

The [one-sided verifier](verify_one_sided_sensor_order.py) installs a sensor enclosing every source, installs payloads in increasing source order, and transports the unique bank containing all later source buds. It retains precisely the old spoke on the spent bank and the new exterior spoke as the payload's two available bottom rails. It then refans the head, traces both actual rails, performs the consecutive printer-pair pillows, and checks which ordinary $Hvs$ triangles witness the inside daughters. Positions and cap offsets are zero-based. The symbol $S_i^j$ means an ordinary sensor visit by cap $i$ beginning at polygon offset $j$. The first visits are already counted by the $W_i$.

For target order $(3,0,2,1)$, the angular word on $f_1$ is
$$
 W_0 R_0\, S_2^7 S_3^7\, W_1 R_1\, W_2 R_2\, W_3 R_3 .
$$
For $(5,0,4,1,3,2)$ it is
$$
 W_0 R_0\, S_2^7 S_4^{11} S_5^{11} S_3^7\, W_1 R_1\,
 W_2 R_2\, S_4^7 S_5^7\, W_3 R_3\, W_4 R_4\, W_5 R_5 .
$$
The second rail has the reversed circular word in both cases. Indeed in the link of $s$ the paired triangles give arcs between the two endpoint directions through the individual printer, transport, or ordinary-visit direction. The arcs have disjoint interiors and thus agree in circular order up to reversal at their ends. After pairing consecutive printers in the six-row case, the first two inside daughters have respectively four and two ordinary witnesses. The third one has none. Removing the high rows' $R_i$ alone therefore does not clear those first two high-to-low angular intervals. These finite words concern the one-bank transport before any additional composite bridge shortcut.
