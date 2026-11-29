# Independent proof audit of universal local encodability in 5 × 3

**Mathematical verdict.** The proof establishes the stated theorem. For every normalized complex $5\times3$ matrix $M$, its two-sided unitary orbit contains a Hilbert–Schmidt orthonormal basis of 15 matrices that includes $M$. The argument covers rank loss, repeated singular values, and every boundary point in the ordered Schmidt simplex. I found no gap requiring a change to the proof.

**Publication finding, 27 November 2026.** The result fills the explicit exception in Eisfeld, Kampermann and Wyderka’s Theorem IV.3. The five-dimensional left-factor basis has a published antecedent in Zimba’s 2006 work and merits a citation in §2. I found no earlier public proof of the full prescribed-spectrum theorem in the sources reviewed. This private audit establishes neither worldwide priority nor a public disclosure date. [EKW, §IV](https://arxiv.org/html/2611.16921v1#S4) · [Zimba, p. 148](https://www.academia.edu/105232756/Anticoherent_Spin_States_via_the_Majorana_Representation)

## 1. The orbit has 15 rays and supplies 15 orthonormal representatives

Use the manuscript’s $F,C,H,D$, with $\phi=(1+\sqrt5)/2$ and $\omega=e^{2\pi i/3}$. The 12 cyclic permutations of $(0,\pm1,\pm\phi)$ are the vertices of an icosahedron. The 12 matrices $T=\langle C,H\rangle$ act transitively on them. Direct multiplication gives $F^TF=I$, $\det F=1$ and $F(0,1,\phi)^T=(0,1,\phi)^T$. On the five neighbors of this vertex, $F$ cycles through

$$
(1,\phi,0),\quad(-1,\phi,0),\quad(-\phi,0,1),\quad(0,-1,\phi),\quad(\phi,0,1).
$$

Their antipodes and the two axial vertices exhaust the vertex set. Hence $F$ is a fivefold rotation. Its cyclic subgroup intersects $T$ trivially, so the five sets $F^kT$ give 60 distinct rotations. A rotation of the solid is determined by the image of a vertex and of one specified neighbor, with at most $12\cdot5$ choices. This proves closure and identifies the displayed list as the full rotation group $G\simeq A_5$, independently of the verifier’s multiplication table.

Put $d=\phi-1$. The cyclic diagonals of each of $2F$ and

$$
2F^2=\begin{pmatrix}-\phi&-1&d\\1&-d&\phi\\-d&\phi&1\end{pmatrix}
$$

have absolute entries $1,\phi,d$, whose squares sum to 4. Transposition covers $F^3,F^4$. Thus for every nonidentity power, $\langle D,F^rD(F^r)^T\rangle=(1+\omega+\omega^2)/3=0$. Conjugation by $C$ multiplies $D$ by $\omega^2$. At fixed $k$, the three right factors $F^k C^\ell e_z$ form an orthonormal frame. These facts give the 15 orthonormal simple tensors directly.

The stabilizer of the **ray** of $v=D\otimes e_z$ is $H$, since the 15 representatives are pairwise orthogonal and $h v=h_{zz}v$ under the tensor action. The vector stabilizer has order two. The full vector orbit therefore consists of 30 vectors in opposite pairs. The basis uses one representative per ray, including $v$. The same stabilizers survive each commuting unitary deformation.

## 2. The icosahedral representation and its central projections

The action on $W=\mathrm{Sym}^2_0(\mathbb C^3)$ is unitary for the Hilbert–Schmidt metric. For $t=\mathrm{tr}(g)$, the rotation eigenvalues $1,e^{i\theta},e^{-i\theta}$ give $\mathrm{tr}(g^2)=t^2-2t$. Consequently

$$
\chi_W(g)=\tfrac12(t^2+\mathrm{tr}(g^2))-1=t^2-t-1,\qquad
\chi_{W\otimes\mathbb C^3}(g)=t(t^2-t-1).
$$

In the manuscript’s class order $3,-1,0,\phi,1-\phi$, the tensor character is $(15,-1,0,0,0)$. The class sizes $1,15,20,12,12$ also follow by counting rotations about opposite edges, faces and vertices. The two triplet characters come from the actual rotation representation and its $\sqrt5$-conjugate. The four-dimensional character comes from the permutation action on the five tetrahedra with the constant line removed. The five-dimensional one is $\chi_W$. Taking class-weighted inner products gives multiplicities $0,1,1,1,1$ for the trivial, $3,3',4,5$ characters. Thus the four nonzero central projections have ranks $3,3,4,5$. The trivial group-algebra idempotent acts as zero on the entire tensor space.

Schur orthogonality gives the manuscript’s central projectors. The characters are real and inversion invariant, so the formula using $\rho(g)$ has the required adjoint convention. The resulting phase operator is unitary and commutes with $G$. Applying it to all 15 orthonormal representatives preserves their inner products and makes them local translates of a common deformed seed. The phase operator itself can be entangling.

## 3. A separate exact calculation of the four coefficient pairs

Use the $H$-character $h\mapsto h_{zz}$. Its multiplicity in each nontrivial irrep is $(d_r-\chi_r(-1))/4=1$. The $x$-column of its tensor space is a multiple of $E_{xz}+E_{zx}$, the $y$-column a multiple of $E_{yz}+E_{zy}$, and the $z$-column is diagonal traceless. All three columns are orthogonal for the Hermitian metric. If $a,b$ are coordinates along the **unit** off-diagonal tensors, the three Gram eigenvalues are $|a|^2,|b|^2,1-|a|^2-|b|^2$.

I recomputed $a,b$ using only the 12 conjugates $tFt^{-1}$, $t\in T$. These form an entire conjugacy class since $T$ moves the oriented fivefold axis through all 12 vertices. Write $s=\sqrt5$, let $K=\sum_{t\in T}\rho(tFt^{-1})$, and use the following unnormalized basis for the character space. The first two elements are the displayed off-diagonal tensors in their respective columns. The last two are $E_{xx}-E_{zz}$ and $E_{yy}-E_{zz}$ in column $z$. Acting on those four basis elements gives

$$
4K=\begin{pmatrix}
-2+2s&4s&-8-2s&-7-s\\
4s&6-2s&-3-3s&-6s\\
-6-2s&-4&-4+2s&-3+3s\\
-4&2-6s&1+s&4-2s
\end{pmatrix}.
$$

The characteristic polynomial of $K$ is $X(X+3)(X^2-4X-16)$. The class-sum scalar $12\chi_r(F)/d_r$ identifies the four eigenvalues, in manuscript order, as $2+2s,2-2s,-3,0$. For each eigenvalue $e$, apply $\prod_{e'\ne e}(K-e'I)/(e-e')$ to $(0,0,1,\omega)^T/\sqrt3$. Multiply its first two coordinates by $\sqrt2$ to convert to the unit tensor basis. This gives the following exact triples. Each mixed product is real.

| Summand | $\lvert c_x\rvert^2$ | $\overline{c_x}c_y$ | $\lvert c_y\rvert^2$ |
|---|---:|---:|---:|
| $3$ | $3/50$ | $3/50$ | $3/50$ |
| $3'$ | $(3+s)/50$ | $-1/25$ | $(3-s)/50$ |
| $4$ | $(14-6s)/225$ | $4/225$ | $(14+6s)/225$ |
| $5$ | $1/18$ | $-1/18$ | $1/18$ |

All first coordinates are nonzero. Making each positive by its own phase yields the signed pairs $(p,p),(q,-m),(u,n),(h,-h)$ from (3), where $p=\sqrt6/10,\ q=(1+s)/10,\ m=(s-1)/10,\ u=(3-s)/15,\ n=(3+s)/15,\ h=\sqrt2/6$. In particular, the same phase multiplies both entries of each pair. This checks the relative signs, the tensor normalization, and the four independent choices of phase without using the 60-term coefficient sums in (4).

## 4. The fixed-length quotient includes every degenerate configuration

Let $X=pz_1+qz_2,\ Y=uz_3+hz_4$, $x=|X|,\ y=|Y|$, and $R=|X+Y|$. Define $A=q-p,\ B=q+p,\ E=h-u,\ J=h+u$. The inequalities $0<A<E<J<B,\ A+E<B-E,\ 1/\sqrt3<B+J$ follow from the rational bounds in §5 below. The feasible pairs $(x,y)$ are exactly the convex intersection of $[A,B]\times[E,J]$ with $x-y\le R,\ y-x\le R,\ x+y\ge R$.

For $R>0$ put $X+Y=R$ by rotation. One explicit assembly has

$$
u_0=\frac{R^2+x^2-y^2}{2R},\qquad
X=u_0+i\sigma_0\sqrt{x^2-u_0^2},\qquad Y=R-X .
$$

Set $u_1=(x^2+p^2-q^2)/(2x)$ and take

$$
pz_1=(X/x)\big(u_1+i\sigma_1\sqrt{p^2-u_1^2}\big),\qquad qz_2=X-pz_1 .
$$

Use the same formula with $Y,y,u,h,\sigma_2$ to split $Y$. The three signs independently encode all assemblies over each polygon point, with coincident assemblies possible at zero heights. All denominators are positive. Each sign choice is the continuous image of a path-connected polygon, even at collinear sides.

* **Flip the second internal sign.** Set $y=J$. The resulting total lengths, as $x\in[A,B]$ and the joining angle varies, form a continuous interval containing $0$ at $x=J$ and $B+J$ at $x=B$. Every required $R$ thus has a polygon point where the two $\sigma_2$ sheets meet.
* **Flip the joining sign.** A collinear join realizes every $R$ from $0$ to $B-E$ by a difference and every $R$ from $A+E$ to $B+J$ by a sum. The intervals overlap. At such a point the two $\sigma_0$ sheets meet for either internal sign choice.
* **Reverse all signs.** Complex conjugation reverses $(\sigma_0,\sigma_1,\sigma_2)$ and preserves both moduli because the phase coefficients are real. In the reflection quotient, this identification and the two flips reach all eight sheets. Their union in the quotient is path connected. A common path between distinct degeneracies exists within each sheet because the polygon is convex.

At $R=0$, rotate $X$ to $x>0$. Then $Y=-x$ and $x\in[E,J]$. The outer triangle is absent. The second internal sign can flip at $x=J$, and reflection reverses both remaining signs. The quotient is again path connected. Before reflection the sign of $\mathrm{Im}(\overline{pz_1}\,qz_2)$ cannot change, since $[E,J]\subset(A,B)$. Both signs occur. That gives an explicit counterexample to connectedness modulo rotations alone. The statement used in the manuscript holds because $|b|$ descends to the reflection quotient. Its image on each fixed-$R$ level is an interval.

## 5. Both endpoints on every level

Squaring consecutive multiples of $10^{-3}$ bounds $\sqrt5,\sqrt6,\sqrt2$. The resulting bounds on $1000(p,q,m,u,n,h)$ are $(244,323,123,50,349,235)$ below and $(245,324,124,51,350,236)$ above. These give $.078<A<.080,\ .184<E<.186,\ .285<J<.287,\ B>.567$. All decimals in this section are rational numbers.

**The lower endpoint.** On $b=0$ the two pair sums have common length $t$ in $[h-m,h+m]\subset(n-p,n+p)$. In particular $n-p<.106<.111<h-m$ and $h+m<.360<.593<n+p$. The common direction can be fixed because $t>0$. Each of the four internal sign choices varies continuously on this closed interval. The $(m,h)$ pair can flip at its endpoint and reflection reverses both signs, giving a connected quotient. For an independent exact point at its low end in $|a|$, take

$$
z_2=(1+i\sqrt{15})/4,\qquad z_3=1,\qquad
z_1=-(z_2+2)/\sqrt6,\qquad z_4=(2-3z_2)/\sqrt{10}.
$$

All four have unit modulus, and substitution gives $a+b=a-b=0$. Next take $z_2=z_4=1$ and $pz_1+nz_3=m+h$, feasible by the strict interval nesting. Then

$$
|a|\ge q+m+2h-(n-u)>.616>1/\sqrt3 .
$$

The continuous image of this connected zero set under $|a|$ supplies $b=0$ for every target $R$.

**The upper endpoint for small $R$.** Put $R_0=q+h-p-u$, so $.262<R_0<.266$. For $0\le R\le R_0$ choose $z_1=z_3=1$ and $qz_2+hz_4=-t$, where $t=p+u+R$. This is feasible since $q-h<p+u\le t\le q+h$. The real projections along the direction of $-t$ give

$$
\mathrm{Re}\,b=p+n+\frac{1+m/q}{2}\,t
 -\frac{(1-m/q)(q^2-h^2)}{2t}.
$$

Both derivative terms are positive for $t>0$. Since $t>.294,\ m/q>.379,\ p+n>.593,\ q^2-h^2<.050$, this exceeds $.593+1.379\cdot.294/2-.621\cdot.050/(2\cdot.294)>.7429>1/\sqrt2$. The case $R=0$ is included.

**The upper endpoint for large $R$.** Choose $z_2=z_4=-1,\ z_3=1$ and vary $z_1$. For $L=q+h-u,\ N=m+n+h$ one gets $a=pz_1-L,\ b=pz_1+N$. Here $L-p=R_0$ and $L+p>1/\sqrt3$. Eliminating $\mathrm{Re}\,z_1$ gives

$$
|b|^2=p^2+N^2+\frac NL(p^2+L^2-R^2).
$$

Since $p^2=.06,\ .507<L<.510,\ .707<N<.710,\ R^2\le1/3$, the parenthesis exceeds $-.017$ and $0<N/L<1.401$. The last term is at least $-1.401\cdot.017$ even when the parenthesis is negative. Therefore $|b|^2>.06+.707^2-1.401\cdot.017>.5360>1/2$. This includes $R_0$ and $1/\sqrt3$. Combined with §4 and the zero endpoint, this proves the full closed rectangle.

## 6. Transfer to the given matrix, including singular cases

For ordered squared singular values $\lambda_1\ge\lambda_2\ge\lambda_3$ of unit sum, $3\lambda_3\le1$ and $2\lambda_2\le1$. Use the rectangle point $(\sqrt{\lambda_3},\sqrt{\lambda_2})$. The remaining column has squared norm $\lambda_1$. In the matrix interpretation each translate is $L(g)Sg^T$ for the tuned seed $S$ written in an orthonormal basis of $W$.

Choose full SVDs $S=U_S\Sigma V_S^*$, $M=U_M\Sigma V_M^*$ with the same ordered rectangular diagonal. The map $X\mapsto U_MU_S^*\,X\,V_SV_M^*$ sends $S$ to $M$, preserves every Hilbert–Schmidt inner product, and is a single two-sided unitary transformation. All transported matrices lie in the two-sided orbit of $M$, and the identity representative is precisely $M$. No singular value is divided by and no singular-vector basis needs to be unique. Under tensor vectorization, a right unitary may appear transposed or conjugated according to convention. Both conventions give all of $U(3)$.

Separate boundary checks also agree. Matrix units give the product basis. Disjoint cyclic offsets and three Fourier characters give 15 rectangular maximally entangled matrices. At rank two the six two-row matrices in §6 pair disjoint supports and have squared singular values $t,1-t,0$ after embedding. Together with a $3\times3$ orbit basis they give $6+9$ matrices in orthogonal row blocks.

## 7. What was established previously

EKW v1, submitted 12 November 2026, states universal local encodability for $d\times3$ for every integer $d\ge2$ except $d=5$. Proposition IV.1 assumes a commuting group of order equal to the Hilbert-space dimension with traceless nonidentity elements. Proposition IV.2(c,d) and Appendix B.1 give the obstruction at $5\times3$. The numerical searches preceding Conjecture IV.4 concern noncoprime dimensions. Neither that conjecture nor Theorem IV.3 covers the input here. [Version record](https://arxiv.org/abs/2611.16921v1) · [Theorem IV.3](https://arxiv.org/html/2611.16921v1#S4) · [Appendix B.1](https://arxiv.org/html/2611.16921v1#A2.SS1)

The obstruction can be seen directly. The abelian regular character makes the common eigenlines simple and forces a seed to have equal weights on them by Fourier inversion. For commuting tensor products the two local commutator phases are inverse, with orders dividing both 5 and 3, hence both equal one. A simultaneous product eigenbasis follows. A flat seed with spectrum $(1/2,1/2,0)$ would then have right Gram matrix $(I-ww^*)/2$ with $|w_j|=1/\sqrt3$. Rephasing makes the null vector constant. Every flat row then sums to zero and belongs to one of two orthogonal Fourier lines in $\mathbb C^3$. Five rows of squared norm $1/5$ yield nonzero weights $k/5,(5-k)/5$, incompatible with $1/2,1/2$. The manuscript’s 15 representatives are cosets in a group of order 60, so this obstruction and the new theorem are compatible.

Zimba’s 2006 paper, p. 148, already constructs five mutually orthogonal spin-2 tetrahedral rays by successive $2\pi/5$ rotations. The identification with the left factor follows from $W$ being spin 2 and $\mathbb C D$ having tetrahedral symmetry under $T$. Its four Majorana stars must form one tetrahedral orbit, since the smallest orbit of $T$ on the sphere has four points. The two choices are the vertex and dual-vertex tetrahedra. The fivefold orbit gives the same geometric basis up to conventions. Rudziński, Burchardt and Życzkowski reproduce it in equations (25)–(26) and Fig. 7, with credit to Zimba. The $5\times3$ result adds the right factor, the four projectors, and the proof that every prescribed Schmidt spectrum occurs. [Zimba, original paper](https://www.academia.edu/105232756/Anticoherent_Spin_States_via_the_Majorana_Representation) · [Rudziński, Burchardt and Życzkowski, §4.3](https://arxiv.org/html/2306.00532v3#S4.SS3)

The targeted search also covered equientangled bases, fixed Schmidt number, and subsequent local-encodability work. Guo et al.’s Definition 1 prescribes rank and defines its special family by equal nonzero coefficients. Gheorghiu and Looi give a continuous interpolation in equal local dimensions. Song and Zong’s November 2026 preprint addresses three qubits. None states the prescribed-triple theorem on $\mathbb C^5\otimes\mathbb C^3$. The defensible claim is a resolution of the exception in EKW with a known left-factor ingredient. [Guo et al., Definition 1](https://arxiv.org/html/1501.06400v2) · [Gheorghiu and Looi](https://arxiv.org/abs/1004.1633) · [Song and Zong](https://arxiv.org/abs/2611.19367)

## 8. Reproduction and scope of the signature

The manuscript and its distributed verifier had the following SHA-256 digests at review time.

| File in the project | SHA-256 |
|---|---|
| `research/ule_5x3.tex` | `980af2f04710d8ec4f826a8f36bbeb0b7aafc3f1eadc65d63326f4b2db3bf786` |
| `outputs/verify_5x3.py` | `13a1d9c9d938b5643de71b9dc28db446751e68977d968004471ad00081a505dc` |

1. **Distributed exact verifier.** From the source project, `python3 -I -B outputs/verify_5x3.py` completed with exit status 0, assertions enabled, on Python 3.14.4. Peak resident memory was 12,440 KiB. It checked all $60^2$ products, class convolutions, the projected off-diagonal Gram triples, and rational enclosures for the covering inequalities. The quotient topology and final unitary transfer require the arguments above.
2. **Independent exact computation.** The attached `verify_class_sum.py` reproduces §3 with rational arithmetic in $\mathbb Q(\sqrt5)$ using Python’s standard library. Peak memory was 13,648 KiB. It verifies that the four-dimensional subspace is preserved, each interpolated projector has rank one there, their sum is the identity, and the four complex Gram triples have the stated values.
3. **Attempted numerical counterexamples.** A direct solve of (3) at 154 rectangle targets covered the four corners, an $11\times11$ grid, and 11 targets each at $R_0$ and $R_0\pm10^{-9}$. Every point was recovered on the first start, with maximum absolute modulus error $1.5\times10^{-12}$. A separate test constructed the full representation from a rotation axis and angle, formed the projectors by numerical diagonalization, and transported 25 complete bases to specified complex input matrices. Inputs included rank one, balanced and unbalanced rank two, equal triples, pairs of equal and nearly equal values, and 16 interior samples. Across all 375 matrices the maximum Gram-entry error was $3.11\times10^{-15}$, maximum singular-value error $7.04\times10^{-14}$, and maximum Frobenius error at the prescribed input $9.73\times10^{-14}$. The numerical probes used deterministic random seeds 16921 and 51103, NumPy 2.3.5, SciPy 1.16.3, and less than 74,000 KiB per process. Their purpose was to expose implementation and sign errors. The universal quantifier follows from §§1–6.

The accompanying `audit_checks.zip` contains the three independent replay scripts and `verify_signature.py`. Its SHA-256 is `6df24689c7feaa2ddd34cfca982d77daea6a42f888c35e6d5adae773a693d675`. To verify the report after extracting the archive, run `python3 verify_signature.py /path/to/ule_5x3_signed_audit.md` with Python’s `cryptography` package installed. The script checks an Ed25519 signature on the exact UTF-8 bytes preceding the attestation marker. The signature uses a one-time local audit key. It records this review’s contents and signer attribution without an external identity certificate or timestamp.

**Signed by Codex, independent mathematical auditor.** 27 November 2026, America/Toronto. Private research review.

<!-- BEGIN ED25519 AUDIT ATTESTATION -->
Public key (base64) pt6spn11ngPyAZhPx62+mQ3f1MRikMiWEOZzaEU293s=
Signature (base64) wWZ8Ig+qG1BAUPBhf09SUyVlOq+cmRGNhqYpsRVKQqgcyYAT4EhGEz6zuZHHf3e+BNFoXKx/9EVj+fl0yA4EBg==
