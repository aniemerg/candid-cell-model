"""Optional CD98 maturation history on the existing SLC3A2 protein stock.

The standard matched run fixes an average N-glycan demand. A separate
sensitivity asks what happens if the cell keeps making polypeptides
during *complete* loss of transfer. Track the subset of the same heavy
chains synthesized during the deficit. No extra protein pool or cost.

Human SLC3A2 P08195 is in Turiák et al.'s detected HeLa N-glycoproteins
(doi:10.1038/s41598-019-51428-x). In HEK293 overexpression, the four-site
nonglycosylated CD98 mutant gave about 2.0 vs 3.25 pmol/mg protein/min
histidine uptake at 5 µM in Fig. 7B, doi:10.1038/s41598-022-18779-4.
Transfer a rounded 60% effective retained contribution. This readout
includes other transporters, trafficking and stability. It is a scenario,
not an estimate of the HeLa surface fraction or the xCT-specific effect.
"""

from math import isfinite

from .network import TASKS
from .residues import site_members

RETAINED = 0.60


def transfers(result):
    q = result.genome.products.get("MAM00140r")
    return 0.0 if q is None else float(q @ result.paths[TASKS])


class Maturation:
    def __init__(self, program, retained):
        if not isfinite(retained) or not 0.0 <= retained <= 1.0:
            raise ValueError("Use a retained CD98 fraction in [0, 1]")
        member = site_members(program)["SLC3A2"]
        self.cohort = member.cohort
        self.index = i = program.names.index(member.cohort)
        self.chains = program.chains[i]
        self.copies = member.copies * program.c.size_scale
        self.intrinsic = program.intrinsic[i]
        self.retained = retained

    def fraction(self, label, proteins):
        stock = proteins[self.index]
        return min(1.0, max(0.0, label / stock)) if stock > 0.0 else 0.0

    def competence(self, label, proteins):
        return 1.0 - (1.0 - self.retained) * self.fraction(label, proteins)

    def derivative(self, label, proteins, expr, request, result):
        # Normalized chain equivalents per hour, matching Program.flux.
        # This binary label only distinguishes complete failure of core
        # transfer from the reference occupancy scenario. A detected site
        # is not a measured probability of maturation of each chain.
        i = self.index
        born = expr.complete_h[i] / self.chains if transfers(result) <= 0.0 else 0.0
        stock = proteins[i]
        extra = request.bulk.retired.get(self.cohort, 0.0) / stock if stock > 0 else 0.0
        # Same intrinsic, induced loss and dilution as the parent cohort.
        # Protein disposal belongs to the host. No extra residue release.
        return born - (self.intrinsic + extra + expr.growth) * label
