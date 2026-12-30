"""Passive reaction records for chemistry already owned by HeLa.

These are the rates actually used by the host equations. The release
direction can be the reverse of the host's positive direction. No rate
here is used in planning or as a new source of material or energy.
"""

import numpy as np

from .units import H

# See runs/hela/metabolism.py Model.rates and derivative, lower.py
# Model.flux, fuel.py Supply.allocate and cell.py Cell.rhs. Treat
# proton, water and sodium buffers as in the parent kinetic equations.
# GLUD is the opening step of the host glutamate oxidation lump. Do
# not equate the aggregate respiratory ATP yield (including GTP) with
# ATP synthase turnovers, nor reverse the one-way MAR04928 to fit MCT.
DIRECT = {
    "MAR03802": "GLUD deamination at entry to the host oxidation lump",
    "MAR04358": "Pyruvate kinase",
    "MAR04368": "Phosphoglycerate kinase",
    "MAR04373": "GAP dehydrogenase",
    "MAR04379": "Phosphofructokinase",
    "MAR04388": "Lactate dehydrogenase",
    "MAR04394": "Hexokinase",
    "MAR05029": "Glucose carrier",
    "MAR05998": "Lactate carrier",
    "MAR09133": "Pyruvate exchange",
}
FIELDS = tuple(f"{r}_{k}_pmol" for k in ("net", "gross") for r in DIRECT)


def recorded(m):
    """fmol per living cell per hour in native MAR direction."""
    f, lower = m.channel.base, m.lower_path
    values = (
        -m.amino_acid.deamination,
        lower.pk,
        lower.pgk,
        -lower.gap,
        m.pfk,
        f.lactate,
        f.glucose_phosphorylation,
        f.glucose_out - f.glucose_in,
        -m.lactate_export,
        m.pyruvate_export,
    )
    # Only GLUT exposes both one-way fluxes separately. For the other
    # laws, integrate absolute instantaneous net rate before cancellation
    # across time. Do not infer microscopic forward and backward traffic.
    gross = [abs(v) for v in values]
    gross[7] = f.glucose_out + f.glucose_in
    return (H * v for v in (*values, *gross))


class KineticRecords:
    """Map the cell's paid transfers to release IDs after integration."""

    def __init__(self, adapter):
        from .adapter import LEDGER
        from .network import EXTERNAL

        g, n = adapter.solver.genome, adapter.net
        s = g.s
        self.n = n
        self.panel = g.projected
        self.direct = np.array([s.rx[k] for k in DIRECT])
        self.labels = {s.rx[k]: v for k, v in DIRECT.items()}
        self.oxygen = s.rx["MAR09048"]
        self.labels[self.oxygen] = "Respiratory oxygen exchange, net of full allocation"
        self.ledger = adapter.y.ledger.start + LEDGER.index(FIELDS[0])
        self.oxygen_index = adapter.y.ledger.start + LEDGER.index("oxygen_pmol")
        # Only real bath substrates/products have an exchange ledger. Each
        # native exchange is -1 on the extracellular row. Its required net
        # value therefore equals the extracellular *production* in S v.
        # Use the original kinetic path coefficients before adding whole
        # transfers, which are already present in the full LP solution.
        medium = {}
        self.claims = dict(g.exchanges)
        for key_name, name in EXTERNAL.items():
            key = name + "[e]"
            if key in n.keys and np.any(n.row(key)):
                j = s.exchanges[s.by_name[key]]
                medium[j] = n.row(key)
                self.labels[j] = "Exchange with the kinetic medium"
                if self.claims.setdefault(j, key_name) != key_name:
                    raise ValueError(f"Conflicting medium mapping for {s.ids[j]}")
        self.exchanges = np.array(list(medium))
        self.signs = np.array(list(medium.values()))
        self.boundaries = {
            s.rx["MAR09034"]: (s.rx["MAR05029"], 1),
            s.rx["MAR09135"]: (s.rx["MAR05998"], -1),
        }
        for j in self.boundaries:
            self.labels[j] = "Exchange with the host medium"
        self.claims.update(
            {s.rx["MAR09034"]: "glucose", s.rx["MAR09135"]: "lactate", s.rx["MAR09133"]: "pyruvate"}
        )
        self.tracked = np.zeros(len(s.ids), dtype=bool)
        self.tracked[self.panel] = True
        if self.tracked[list(self.labels)].any():
            raise ValueError("A kinetic reaction was reported by two owners")
        self.tracked[list(self.labels)] = True

    def add(self, state, paths, net, gross):
        """Add integrated host and panel extents, leaving the LP ledger intact."""
        net[self.panel] += self.n.paths @ paths
        gross[self.panel] += np.abs(self.n.paths) @ paths
        net[self.exchanges] += self.signs @ paths
        gross[self.exchanges] += np.abs(self.signs) @ paths
        signed, absolute = state[self.ledger : self.ledger + len(FIELDS)].reshape(2, -1)
        net[self.direct] += signed
        gross[self.direct] += absolute
        for j, (k, direction) in self.boundaries.items():
            i = self.direct.tolist().index(k)
            net[j] += direction * signed[i]
            gross[j] += absolute[i]
        oxygen = state[self.oxygen_index] - self.n.aux_o2 @ paths
        net[self.oxygen] -= oxygen
        gross[self.oxygen] += oxygen

    def exchanges_by_pool(self, arm, state, paths, net):
        """Independently compare total MAR net uptake with the well ledger."""
        from runs.hela import cell as host
        from runs.hela import fuel, metabolism

        from .genome_input import BUFFER
        from .network import BATH

        debit = dict(zip(BATH, self.n.external @ paths, strict=True))
        debit.update(
            glucose=state[host.POS["glucose_net_pmol"]],
            lactate=-state[host.POS["lactate_out_pmol"]],
            pyruvate=-state[host.BIO][metabolism.J["pyruvate_out_pmol"]],
            O2=state[self.oxygen_index],
            Q=state[host.FUEL][fuel.J["glutamine_in_pmol"]],
        )
        # The same linoleate reaction can consume defined medium and serum
        # fatty acid. Only their sum has a unique exchange reconstruction.
        debit["FA"] += debit.pop("linoleate")
        incoming = dict.fromkeys(debit, 0.0)
        for j, k in self.claims.items():
            if k not in BUFFER:
                incoming["FA" if k == "linoleate" else k] -= net[j]
        for key, amount in debit.items():
            yield dict(
                arm=arm,
                pool=key,
                well_uptake_pmol=amount,
                MAR_uptake_pmol=incoming[key],
                residual_pmol=incoming[key] - amount,
            )
