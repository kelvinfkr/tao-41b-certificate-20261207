# A 1.7268 upper-bound candidate for Tao 41b

The exact target is \(T=4317/2500=1.7268\), improving the listed \(1727/1000\) by \(1/5000\). The verified finite claim is that every placement in the seven-dimensional rational root has an enclosing intersection of area strictly less than \(T\). Combined with Kirschenman's continuous-motion reduction and its middle-strip repair, this gives \(C_{41b}\le T\). The continuous-motion reduction and the tangent estimates are unrefereed. [Published definition and benchmark](https://github.com/teorth/optimizationproblems/blob/82efea5e49b05f002365c6fb2d52dd1a57e804ad/constants/41b.md) · [Kirschenman's reduction and tangent bounds](https://github.com/willk30/optimization-certificates/blob/621a2b015a687491d4b30f5d428d61a380baf2cf/c41b-upper/PROOF.md) · [Pinho's angle choice and crossing-time repair](https://github.com/rpinho/math-certificates/blob/ef20ed5c219ae9bc4511626b89e01aa122f3a0f5/c41b/upper-round1/PROOF.md)

## Continuous placement reduction

Use the common entry strip and the corridor poses L(\(\alpha\)), R(\(\beta\)), L(\(\beta\)), R(\(\alpha\)), where \(\sin\alpha=705/1217=s\), \(\cos\alpha=992/1217=c\), and \(\beta=\pi/2-\alpha\). The exact norm identity is \(705^2+992^2=1217^2\). The two strip margins \(T-1/s=197/352500\) and \(T-1/c=309991/620000\) are positive. Also \(T^2-2=6136489/6250000>0\).

In the repaired proof for gaps greater than one sofa diameter, the first time that the sofa's highest point reaches the exit-arm level and the last time its lowest point reaches the entry-arm level are wholly in the middle strip. The initial and final segments admit the separate L-corridor reductions even with backing up. The horizontal-slice exclusion at lifted angles \(-\pi/4\) and \(3\pi/4\), followed by the strip inequalities and continuity, forces both angles on each segment for a sofa with area exceeding \(T\). Anchor the first pose at horizontal coordinate zero.

Let \(A=(1+s+c)c/s=61504/18255\) and \(B=(1+s+c)s/c=33135/19472\). Connectedness and the one-arm strip estimates give L heights \([-1697/1217,1]\) and R heights \([0,2914/1217]\). Horizontal projection within the common height-one strip gives the following necessary intervals for any potentially violating placement.

| Pose | Required horizontal extent | Root extent |
| --- | --- | --- |
| First | \(0\), fixed by translation | \(0\) |
| Second | \([-100321/30000,100321/30000]\) | \([-17/5,17/5]\) |
| Third and fourth | \([-45742633/9127500,10201797/6085000]\) | \([-51/10,17/10]\) |

The second interval has margin \(1679/30000\) at both endpoints. The third and fourth each have margins \(807617/9127500\) on the left and \(142703/6085000\) on the right. Thus the original larger root still covers every placement required at the smaller threshold.

## Exact finite coverage

The candidate retains Pinho's public partition and recursively bisects any leaf whose area computation does not close at the tighter threshold. Every added node splits one of the seven coordinates at its rational midpoint and includes both children. In the final certificate the tree parser visits 5,829,579 nodes and 2,914,790 terminal leaves, with 281,118 added bisections. The exact arithmetic checks all leaves via the same four-corridor area enclosure, considering each of the sixteen convex arm intersections as needed. The remesher's largest returned rational for a leaf is recorded in the log and remains strictly below \(T\). That returned rational is an upper estimate for the leaf.

The certificate interface re-evaluates every leaf of the emitted tree using the unmodified public referee C/GMP geometry kernel. The constructor and the replay differ in how the partition is produced. For independent mathematical audit a separate implementation of the leaf-bound arithmetic is available in Kirschenman's original verifier2.c, which uses inclusion–exclusion. The SHA-256 manifest records the frozen data and the remesher log. [Kirschenman's alternative C/GMP verifier](https://github.com/willk30/optimization-certificates/blob/621a2b015a687491d4b30f5d428d61a380baf2cf/c41b-upper/verify/verifier2.c)

## Replay

Run the bundled unmodified geometry kernel through the independent replay wrapper. Python, a C11 compiler supporting signed 128-bit integers and GMP are required.

~~~sh
python3 replay/check.py cert.json --prefix-depth 7 --jobs 5
~~~
