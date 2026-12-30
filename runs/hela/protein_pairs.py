"""Reversible competition among soluble Complex Portal and contact pairs.

Use the bl_cpx stock semantics and association equations for complexes
with two chains, two opposite reactions and no co-substrate. Each pair
is a subset of its two delivered cohorts. Translation and chain loss
remain in Expression and Delivery. Retirement of either chain frees the
other, and growth dilutes the whole particle once. There is no removal
of an extra monomer when the dimer state is allocated.

This is a HeLa sensitivity scenario. The CPX sources document contact,
not binding affinity or gene regulation. Preserve the donors' relative
association, dissociation and crowding, choosing 1 µM cytosol-equivalent
as the encounter amount and 10 min as this family's time scale. This
absorbs nuclear volume, accessibility and rapid nucleocytosolic exchange
of cytosol-indexed partners such as ATF4 (bl_cpx_6521, bl_cpx_6526).
Explicit nuclear import clients must already have completed that step.

FOS, JUN, ATF4 and RAN left after these assignments feed the existing
promoter and transport laws. No new promoter is inferred from binding.
Exposure to turnover also changes with the free partner fraction, using
the same reference-normalized sensitivity as quality_control.py.
Competing isoforms without a unique accession, membrane
insertion, additional cargo-loading steps and longer assembly sequences
require different owners.

Partner contacts use the mass-action law in runs.partner_binding on
the same encounter scale. Keep the HeLa cohort starts and replacement
hazards. The donor's hepatocyte transcript start and optional absence
of a resident pool are alternative scenarios. Reversible occupancy
offers partial protection rather than indefinitely blocking retirement.
"""

from dataclasses import dataclass
import re

import numpy as np

from .complex_rosters import expressed, rosters
from . import partner_rosters


# The native importins and extracellular/coat pairs already have service
# or cargo owners. Only the indicated soluble cytosolic alternatives
# have a two-chain topology without additional clients in this projection.
SOLUBLE = {"CPX-18979", "CPX-26723", "CPX-8838"}
COMPLEXES = tuple(
    r for r in rosters()
    if r.status == "resolved" and r.matches(expressed()) and not r.chemicals
    and (r.compartment == "nucleus" or r.cpx in SOLUBLE)
    and sum(m.copies for m in r.members) == 2
    and len(r.bindings) == 1 and len(r.bindings[0].reactions) == 2
)
CONTACTS = tuple(r for r in partner_rosters.rosters()
                 if r.status == "resolved" and r.matches(expressed()))


def _terminal():
    rows = {}
    for r in partner_rosters.rosters():
        if r.status == "qualified" and r.matches(expressed()):
            rows.setdefault(r.group, []).append(r)
    for group, alternatives in rows.items():
        # Identical affinities make the total contact independent of
        # terminal acetylation. Pair once and report both contributions.
        if (len(alternatives) != 2 or {r.form for r in alternatives} != {"plain", "acetyl"}
                or len({(r.members, r.compartment, r.association_per_u_t, r.release_per_t, r.scale_u)
                        for r in alternatives}) != 1):
            raise ValueError(f"Separate kinetics needed for {group}")
        yield alternatives[0]


TERMINAL = tuple(_terminal())
PAIRS = COMPLEXES + CONTACTS + TERMINAL
# NUTF2 shuttles as the already explicit Ran-GDP return carrier. Do
# not require another NUTF2 molecule to import it as generic cargo.
NUCLEAR_ENTRY = frozenset(r.members[0].gene for r in CONTACTS
                          if r.compartment == "nucleus" and r.members[0].gene != "NUTF2")
GENES = tuple(sorted({(m.gene, m.accession) for r in PAIRS for m in r.members}))


def _coefficient(value, units):
    number, suffix = value.split(" ", 1)
    if suffix != units or re.fullmatch(r"[0-9]+(?:\.[0-9]+)?", number) is None:
        raise ValueError(f"Unexpected CPX parameter {value!r}")
    return float(number)


def _rates(row):
    if isinstance(row, partner_rosters.Roster):
        if row.scale_u is not None:
            raise ValueError(f"Unexpected contact saturation in {row.group}")
        return 6. * row.association_per_u_t, 6. * row.release_per_t, 0.
    route, = row.bindings
    rates = dict(route.parameters)
    for key, value in route.arguments:
        if key in rates:
            rates[key] = value
    homo = len(row.members) == 1
    factor = 0.5 if homo else 1.
    expected = "binding * left * left / 2" if homo else "on_rate * left * right"
    if "scale" in rates:
        expected += " / (1 + left / scale)" if homo else " / (1 + (left + right) / scale)"
    release = "release * pair" if homo else "off_rate * pair"
    if {r.rate for r in route.reactions} != {expected, release}:
        raise ValueError(f"Unmapped two-chain kinetics in {row.cpx}")
    on = _coefficient(rates["binding" if homo else "on_rate"], "/ (U * T)")
    off = _coefficient(rates["release" if homo else "off_rate"], "/ T")
    inverse_scale = factor / _coefficient(rates["scale"], "* U") if "scale" in rates else 0.
    return 6. * factor * on, 6. * off, inverse_scale


@dataclass(frozen=True)
class Binding:
    free_u: np.ndarray
    available_u: np.ndarray
    formed_u_h: np.ndarray
    broken_u_h: np.ndarray

    def changes(self, paired, growth_h):
        return self.formed_u_h - self.broken_u_h - growth_h * paired


class ProteinPairs:
    def __init__(self, program, reference_u):
        self.genes = tuple(g for g, _ in GENES)
        self.n = len(self.genes)
        index = {g: i for i, g in enumerate(self.genes)}
        full = {g: i for i, g in enumerate(program.names)}
        self.indices = np.array([full[g] for g in self.genes])
        self.left, self.right = np.array([[index[m.gene] for m in row.members
                                          for _ in range(m.copies)] for row in PAIRS]).T
        self.size = len(PAIRS)
        self.on, self.off, self.saturation = np.array([_rates(r) for r in PAIRS]).T
        self.labels = tuple(row.cpx for row in COMPLEXES) + tuple(r.group for r in CONTACTS + TERMINAL)
        self.terminal = tuple(r.members[0].gene for r in TERMINAL)
        self.terminal_indices = np.array([full[g] for g in self.terminal])
        # bl_cpx_6526 restricts CEBPB pairing to LAP. Neither frozen
        # table resolves translation starts. Reserve an assumed half
        # for the remaining isoforms instead of counting them all as LAP.
        self.share = np.array([.5 if g == "CEBPB" else 1. for g in self.genes])
        reference = np.array([reference_u[g] for g in self.genes])
        pool = reference * self.share
        loss = self.loss(program.intrinsic) + program.c.growth
        free = pool.copy()
        for _ in range(200):
            paired = self.association(free) / loss
            bound = self.reserved(paired)
            if np.max(np.abs((free + bound - pool) / pool)) < 1e-10:
                break
            # Damped iteration of the free fractions at constant input.
            free = .5 * (free + pool * free / (free + bound))
        else:
            raise ValueError("Unable to partition the starting dimer stocks")
        self.start = paired
        self.reference = {**reference_u, **dict(zip(self.genes, reference - bound, strict=True))}
        self.exposed_at_start = 1. - bound / reference

    def exposure(self, paired, delivered, bias):
        # A bound partner can mask an exposed interface. The pulse-chase
        # evidence in quality_control.py motivates this sensitivity, not
        # a measured protection factor for any one bZIP dimer.
        sites = delivered[self.indices]
        bound = self.reserved(np.maximum(0., paired))
        fraction = np.divide(bound, sites, out=np.zeros_like(bound), where=sites > 0.)
        return (1. + bias * np.maximum(0., 1. - fraction)) / (1. + bias * self.exposed_at_start)

    def reserved(self, paired):
        return (np.bincount(self.left, paired, minlength=self.n)
                + np.bincount(self.right, paired, minlength=self.n))

    def association(self, eligible):
        a, b = eligible[self.left], eligible[self.right]
        return self.on * a * b / (1. + self.saturation * (a + b))

    def loss(self, intrinsic):
        h = intrinsic[self.indices]
        return self.off + h[self.left] + h[self.right]

    def prepare(self, paired, delivered, activity, intrinsic):
        material = np.maximum(0., paired)
        total = np.maximum(0., delivered[self.indices])
        bound = self.reserved(material)
        remainder = total * self.share - bound
        factors = activity[self.indices]
        eligible = np.maximum(0., remainder) * factors
        return Binding(remainder, np.maximum(0., total - bound) * factors,
                       self.association(eligible), self.loss(intrinsic) * material)

    def readouts(self, paired, binding, marked, chains):
        # Random mixing of this contact subset with the same incoming
        # cohort. Terminal marks have no affinity effect in either donor.
        fraction = np.divide(marked, chains, out=np.zeros_like(marked), where=chains > 0.)
        contacts = paired[len(COMPLEXES) + len(CONTACTS):]
        return {
            "cpx_dimer_routes": float(len(COMPLEXES)),
            "binary_partner_routes": float(len(CONTACTS) + len(TERMINAL)),
            "binary_partner_occupied_u": paired[len(COMPLEXES):].sum(),
            "binary_partner_min_plain_copies": (chains - marked).min(),
            **{f"{r.group}_acetyl_u": f * value
               for r, f, value in zip(TERMINAL, fraction, contacts, strict=True)},
            **{f"{r.group}_plain_u": (1. - f) * value
               for r, f, value in zip(TERMINAL, fraction, contacts, strict=True)},
            "cpx_dimer_occupied_u": paired[:len(COMPLEXES)].sum(),
            "cpx_dimer_binding_u_h": binding.formed_u_h[:len(COMPLEXES)].sum(),
            "cpx_dimer_release_u_h": binding.broken_u_h[:len(COMPLEXES)].sum(),
            "binary_partner_binding_u_h": binding.formed_u_h[len(COMPLEXES):].sum(),
            "binary_partner_release_u_h": binding.broken_u_h[len(COMPLEXES):].sum(),
            "cpx_dimer_min_free_u": binding.free_u.min(),
            "cpx_dimer_min_pair_u": paired.min(),
            "cpx_dimer_partition_error_u": float(self.reserved(paired).sum() - 2 * paired.sum()),
            **{label.lower().replace("-", "_") + "_u": value
               for label, value in zip(self.labels, paired, strict=True)},
            **{f"cpx_{g}_unpaired_u": binding.free_u[self.genes.index(g)]
               for g in ("ATF4", "FOS", "JUN", "CCND1", "RAN")},
        }
