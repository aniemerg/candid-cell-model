# Can one TGT pool meet all four changes?

**No, under this shared cell's constants and enzyme trajectory.** The [earlier calculation](../tools/q_jump.py) gives Asn the entire enzyme. Even ignoring the other tRNAs and assuming unlimited free queuine, it caps the four-hour Asn fraction at 93.36% after starting from the measured 32.43% at three hours. The figure reads 96.97%. Repeating with folded QTRT1 yields 93.32%. These are one-hour bounds. The complete simulations start at zero hours and reach only 23.73% and 23.69%. [One-substrate calculation](results/capacity.csv)

Counting the other three tRNAs makes an important difference. At 10 nM, even putting every eligible chain into a pair during hours 3–4 would fall short with the shared tRNA pool estimates. The same issue recurs during the early high-dose pulse. This conclusion concerns a specific set of assumptions. An inconsistency in the nominal curve cannot by itself identify which assumption or measurement is responsible.

## A joint lower bound

Use [Zhang et al. Fig. S2B/D](https://doi.org/10.1261/rna.075556.120). Assume the sampled gels describe one deterministic culture trajectory for each dose, with the model's constant pools and response law. His and Asn use Q. Asp and Tyr use **total** modified fractions. Adding the Q-only measurements in S3 would count part of the same pool twice. The [data and readings](../data/zhang/) and fitted parameters were already available during development.

Write $P_i$ for tRNA amount, $x_i$ for total modified fraction, $G_i$ for accessible unmodified amount, $w_i$ for substrate weight and $E$ for active TGT. Quantities use U per living reference cell and time in hours. The [shared product law](../../../runs/hela/queuine.py#L52) has

$$
v_i=w_i G_i z,\quad
z=\frac{k_{cat} E\,q/(K_q+q)}{K_r+\sum_i w_i G_i},\quad
P_i x_i'=v_i-\delta P_i x_i.
$$

Here $\delta$ is tRNA loss plus dilution. Glycosylation preserves the modified total. With $0\le G_i\le P_i(1-x_i)$ every positive increase requires at least $P_i[x_i(b)-x_i(a)]_+$ exchanges. Also $x_i'/(1-x_i)\le w_i z$. Integrating and using nonnegative rates yields

$$
\int_a^b k_{cat} E\,dt
\;\ge\;\int_a^b\left(\sum_i v_i+K_r z\right)dt
\;\ge\;\sum_i P_i[x_i(b)-x_i(a)]_+
+\max_i\left[\frac{K_r}{w_i}\log\frac{1-x_i(a)}{1-x_i(b)}\right]_+.
$$

The logarithmic term is paid **once**, using the strongest lower bound on the common exposure. Only the first term counts actual bases exchanged. Both terms together give the required catalytic capacity in U. Setting the loss to zero is deliberately favorable. For a known nonnegative loss history let $D=\int_a^b\delta\,dt$. Because $x_i(t)\ge x_i(a)\exp(-\int_a^t\delta\,dt)$, replacing $x_i(a)$ by $x_i(a)e^{-D}$ in both terms tightens the bound. In the logarithmic term this follows by integrating the additional $\delta x_i/(1-x_i)$ using that floor.

The [calculation](budgets.py) also checks this inequality on each model's own endpoints and integrated free-base saturation. The minimum slack over 72 simulated intervals was positive. The estimates below instead use the measured fractions. They hold the model's chain and growth trajectories fixed. The all-eligible limit is the integral of $k_{cat}$ times the smaller accessible mature chain stock. It grants instantaneous pairing at every time.

## What fails

| Pulse and time interval | Minimum required | Most favorable reading | Direct enzyme | All eligible chains |
|---|---:|---:|---:|---:|
| 10 nM, 3–4 h | 4.0416 | 4.0190 | 2.9896 | 3.9181 |
| 1 µM, 0.5–1 h | 1.5574 | 1.5526 | 1.4817 | 1.9590 |
| 1 µM, 1.5–2 h | 2.1483 | 2.1420 | 1.4873 | 1.9590 |

These are the three adjacent intervals exceeding direct capacity among 18 examined. All entries are integrated amounts, so divide by interval length for hourly rates. At 10 nM the individual minimum exchanges are 0.0014, 0.4221, 0.0441 and 0.1056 U for His, Asn, Asp and Tyr. The common term is 3.4684 U, set by Asn. The model's actual free-base exposure reduces its available 2.9896 U to 0.7816 U. Its own simulated endpoints require at least 0.7676 U with model renewal. [All intervals and variants](results/joint_capacity.csv)

The favorable reading moves every start up and every end down by 0.0005 fraction, respecting 0–1. Removing just the 10 nM all-paired violation takes at least 0.00281 fraction of common endpoint freedom, or 0.281 percentage points. At 1 µM during 1.5–2 h it takes 1.54 points. These are sensitivity thresholds for the necessary condition. They say nothing about experimental variance and do not establish that shifted readings admit a consistent trajectory.

## How much depends on assumed pools?

Using the [existing HeLa pool scenarios](../qdata.py#L47) for this arithmetic alone leaves the direct capacity short at both the 10 nM and 1 µM Asn jumps in all six scenarios. The all-paired result at 10 nM holds with the shared, absolute array and absolute sequencing scenarios. The equal and two ratio-only scenarios allow enough capacity by this criterion. Those three scenarios use just 2 U total across the four species. No simulated stock was reset. [All six sensitivities](results/pool_sensitivity.csv)

The effective $K_r/w_i$, pool composition, active fraction and treatment of population averages all matter. The curves provide strong reasons to check these assumptions and measurement variability before drawing a biological conclusion about maturation. This diagnostic never changes uptake, catalytic speed or starting chains.

## Could changing the common enzyme or queuine history alone suffice?

His and Asn have full access in this profile. Each follows $x_i'=w_i(1-x_i)z-\delta x_i$ with the **same** nonnegative driver $z(t)$. Temporarily let the driver be arbitrarily large and change with time. Write $g=e^{-D}$, $Z=\int_a^b z\,dt$, $x=x_i(a)$ and $y=x_i(b)$. Placing all renewal last gives the least retained product. Placing it first gives the most. This follows by swapping two elementary steps, since renewal multiplies by a factor in $[0,1]$ and exchange moves toward one. Thus

$$
g[1-(1-x)e^{-w_i Z}]\ \le y \le\ 1-(1-gx)e^{-w_i Z}.
$$

If $y<gx$, renewal alone cannot explain the decline. Otherwise the allowed $w_i Z$ runs from $L_i=\max(0,\log[(1-gx)/(1-y)])$ to $U_i=\log[(1-x)/(1-y/g)]$ for $y<g$, with no upper limit for $y\ge g$. For positive exposures a necessary interval for the His/Asn weight ratio is then $[L_H/U_A,U_H/L_A]$. [Calculation](compatibility.py) · [Each interval](results/relative_exposure.csv) · [Combined limits](results/selectivity.csv)

Even granting each endpoint independent ±0.0005 freedom, the 10 nM readings from 0.5–1 h require a ratio at most **4.53** and those from 1.5–2 h require at least **28.93**. Allowing each loss integral to range independently from zero to twice its modeled value leaves the two ranges disjoint (at most 4.66 and at least 27.63). The cell uses 13.12. The model's own 18 simulated intervals admit its ratio even with no endpoint freedom.

For the measured curves, three of 18 adjacent intervals decline too fast at the modeled loss and seven more exclude the model ratio. Across just the 12 intervals with both species increasing, a single constant ratio needs **at least 2.29 percentage points** of uniform endpoint freedom, or 1.98 points with relaxed renewal. These are optimistic lower bounds from bisection. Each interval can pick its own ordering and reuse the same observation at different values. Compatibility would still leave joint attainment open.

Thus even unlimited variation of common supply cannot explain the central readings under full access, fixed preferences and a single deterministic trajectory. Experimental variability, population averaging and substrate-specific access are unresolved. The [displayed Asn gels](gels/) support the direction of the two main jumps but cannot establish their exact magnitudes.
