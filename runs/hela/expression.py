"""One translation budget for the live HeLa projection.

Each explicit protein is removed from the background first. Template
initiation and elongation replace the corresponding effective synthesis.
A single free ribosome pool supports all cytosolic starts. Total occupied
plus free sites are linked to the translated ribosomal protein cohort.
No target is charged for a second time in the background ATP demand.

Conventions and evidence
------------------------
* Copies and lengths come from frozen/abundance (Dolgalev et al.,
  doi:10.3390/ijms24032081, HeLa). Frozen/turnover uses shrinkage of
  intrinsic loss and the 24.67 h growth reference described in turnover.
* Cytosolic ribosome equivalents scale with 28S copies per pg of protein
  in three HeLa rows (Seedhom et al., doi:10.7554/eLife.89015, Fig 6).
  Extra-ribosomal subunits, reserve 80S and processing are unresolved.
  Equating every 28S with one available ribosome is optimistic.
* Template stocks and decay use transcripts.template_stock. The remaining
  templates are allocated to bulk groups in proportion to chain production.
  This is an effective closure, not a gene-resolved RNA-seq measurement.
* 10 amino acids per ribosome corresponds to a nominal 30-nt footprint.
  Committed ribosomes finish when a message disappears. Elongation times
  are exponential at each mean rate as in SC03 translation.Translation.
* AA per second and active fractions are scenarios. Use only the ratio
  of the historical Q/G rates when translating residence times to speed.
  See calibration/hela/data/{codon_use,decoding} and the conditional
  validation on the 15-day rescue. No absolute elongation assay is claimed.
"""

import csv
from dataclasses import dataclass
from functools import lru_cache
import gzip
import json
import math
import re

import numpy as np

from .context import Context, ID, INPUTS
from .decoding import PAIRS, TARGETS, RATE_RATIO
from .ribosomes import DA_PER_PG
from .transcripts import template_stock
from .messages import MessageProgram
from .turnover import GROWTH_H_INV

DATA = INPUTS.parent / "data"
GENES = tuple(ID)
RIBOSOME = "ribosomal_proteins"
OTHER = ("slow", "typical", "fast", "unassigned")
NAMES = GENES + (RIBOSOME, *OTHER)
I = {name: i for i, name in enumerate(NAMES)}
N = len(NAMES)
R = I[RIBOSOME]
# Cytosolic and mitochondrial translation are kept separate.
MITO = "mitochondrial_translation"
CODES = tuple(TARGETS)
BASE_GROWTH = float(GROWTH_H_INV)


def _read(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", newline="") as stream:
        return list(csv.DictReader(stream))


@lru_cache(maxsize=1)
def reference_ribosomes():
    rows = _read(DATA / "translation/hela_paired_mass_ribosomes.csv")
    return float(
        np.median(
            [
                250.0 * float(r["rRNA_28S_copies_per_cell"]) / float(r["protein_pg_per_cell"])
                for r in rows
            ]
        )
    )


@dataclass(frozen=True)
class Cohort:
    name: str
    chains: float
    residues: float
    mass_pg: float
    lost_residues_h: float
    codons: tuple[float, ...]
    assigned: int
    mapped: int
    matched_residue_fraction: float

    @property
    def length(self):
        return self.residues / self.chains

    @property
    def intrinsic(self):
        # Residue-weighted loss retains exact translation demand per group.
        return self.lost_residues_h / self.residues


@lru_cache(maxsize=4)
def cohorts(extra=()):
    stocks = {r["accession"]: r for r in _read(INPUTS / "abundance/copies.csv.gz")}
    losses = _read(INPUTS / "turnover/maintenance.csv.gz")
    codons = {
        r["accession"]: r
        for r in _read(DATA / "codon_use/counts.csv.gz")
        if r["mapping"] == "refseq_exact" and r["canonical_identity"] == "yes"
    }
    typical = json.loads((INPUTS / "turnover/settings.json").read_text())["prior"]["typical"]
    marginal = {
        r["codon"]: float(r["fraction_matched"])
        for r in _read(DATA / "codon_use/fractions.csv")
        if r["mapping_set"] == "canonical_identity"
    }
    fallback = np.array([marginal[c] for c in CODES])
    # Extra explicit cohorts are removed from the bulk groups at source.
    # Leave the original partition reproducible for the locked experiments.
    explicit = {**ID, **dict(extra)}
    if len(set(explicit.values())) != len(explicit) or len(explicit) != len(ID) + len(extra):
        raise ValueError("One explicit cohort per protein accession")
    grouped = {name: [] for name in (*explicit, RIBOSOME, *OTHER, MITO)}
    gene_of = {acc: g for g, acc in explicit.items()}
    for row in losses:
        accession, gene = row["accession"], row["gene"]
        copies = float(row["input_copies"])
        intrinsic = float(row["intrinsic_h_inv"])
        chain = stocks[accession]
        length = float(chain["aa"])
        amount = length * copies
        mass = copies * float(chain["mass_Da"]) / DA_PER_PG
        if accession in gene_of:
            name = gene_of[accession]
        elif gene.startswith("MT-"):
            name = MITO
        elif re.fullmatch(r"RP[LS](?:P)?\d+[A-Z]?", gene):
            # Unique canonical names only. Paralog groups do not define
            # an exact stoichiometric set of complete particles.
            name = RIBOSOME
        else:
            name = (
                "slow"
                if intrinsic < 0.75 * typical
                else "fast"
                if intrinsic > 1.5 * typical
                else "typical"
            )
        match = codons.get(accession)
        ratios = fallback if match is None else np.array([int(match[c]) for c in CODES]) / length
        grouped[name].append((copies, amount, mass, amount * intrinsic, match is not None, ratios))
    # As in ribosomes.synthesis. The 25 pg complement is not a second
    # correction to the 225 pg assigned chains.
    unassigned = 25.0 * DA_PER_PG / 110.0
    grouped["unassigned"].append(
        (unassigned / 472.0, unassigned, 25.0, unassigned * typical, False, fallback)
    )
    answer = {}
    for name, items in grouped.items():
        number, aa, pg, loss, matched, ratios = zip(*items, strict=True)
        flux = np.asarray(aa) * BASE_GROWTH + loss
        weighted = np.average(ratios, axis=0, weights=flux)
        answer[name] = Cohort(
            name,
            math.fsum(number),
            math.fsum(aa),
            math.fsum(pg),
            math.fsum(loss),
            tuple(map(float, weighted)),
            len(items) if name != "unassigned" else 0,
            sum(matched),
            float(np.average(matched, weights=flux)),
        )
    return answer


# Optional intrinsic loss shift from the HeLa mitochondrial fraction
# (Morgenstern et al. doi:10.1016/j.cmet.2021.11.001 Table S6). Fitted
# by calibration.hela.mito_scale to 750 finite targets, excluding every
# gene named by the connected cell. This is the ratio of two rates in h^-1.
# Only apply it to individually tracked proteins treated as fully delivered
# to mitochondria. No change to bulk protein, mitochondrial-encoded chains
# or the cytosolic QTRT complex, even if detected in the same fraction.
MITO_RATE_FACTOR = 0.483404929777201
DELIVERED = frozenset(
    ("MDH2", "GOT2", "SLC25A11", "SLC25A12", "SLC25A13", "GLS", "GLUD1", "SLC25A5", "ATP5F1A")
)


@dataclass(frozen=True)
class ExpressionConfig:
    total_mrna: float = 580000.0
    active_fraction: float = 0.5
    speed_aa_s: float = 6.0
    spacing_aa: float = 10.0
    ribosome_scale: float = 1.0
    decoding: str = "sensitive"
    # Use a family-cross-fitted abundance prior and require message
    # capacity at the current speed. Retain earlier predictions by default.
    template_prior: str = "original"
    mitochondrial_turnover: bool = False

    def __post_init__(self):
        if (
            not all(
                math.isfinite(v) and v > 0
                for v in (
                    self.total_mrna,
                    self.active_fraction,
                    self.speed_aa_s,
                    self.spacing_aa,
                    self.ribosome_scale,
                )
            )
            or self.active_fraction > 1
        ):
            raise ValueError("Require positive translation parameters and a fraction <= 1")
        if self.template_prior not in ("original", "focused", "global"):
            raise ValueError("Unknown transcript prior")
        if self.decoding not in ("neutral", "historical", "sensitive", "eight", "empirical"):
            raise ValueError("Unknown decoding response")


@lru_cache(maxsize=1)
def phenotype():
    general = json.loads((INPUTS / "decoding/settings.json").read_text())
    shift = json.loads((INPUTS / "dwell/settings.json").read_text())
    # Conditional empirical alternative. Use chronic SF versus SFq only.
    rows = _read(DATA / "decoding/primary.csv")
    log_change = {
        r["codon"]: 0.5
        * math.log2(
            float(r["SF_rep1"])
            * float(r["SF_rep2"])
            / (float(r["SFq_rep1"]) * float(r["SFq_rep2"]))
        )
        for r in rows
    }
    center = np.mean([v for c, v in log_change.items() if c not in TARGETS])
    return (
        np.array([general["fractions"]["SFq"][g] for g in PAIRS]),
        shift["estimated_HN_share"],
        shift["estimated_all_share"],
        np.exp2([log_change[c] - center for c in CODES]),
    )


def relative_dwell(fraction, law):
    """Eight per-codon dwell factors, relative to supplemented baseline.

    Other codons have a factor of one. Apply the measured saturated
    contrast only by interpolation in the empirical sensitivity.
    """
    ref, hn, all_share, measured = phenotype()
    f = np.clip(fraction, 0.0, 1.0)
    if law == "neutral":
        return np.ones(8)
    if law == "empirical":
        return 1.0 + (measured - 1.0) * np.repeat(1.0 - np.minimum(f / ref, 1.0), 2)
    if law == "eight":
        s = np.full(4, all_share)
    elif law in ("sensitive", "historical"):
        s = np.array([hn, hn, 0.0, 0.0]) if law == "sensitive" else np.array([1.0, 1.0, 0.0, 0.0])
    else:
        raise ValueError(law)
    dwell = 1.0 - s + s / (1.0 + (RATE_RATIO - 1.0) * f)
    reference = 1.0 - s + s / (1.0 + (RATE_RATIO - 1.0) * ref)
    return np.repeat(dwell / reference, 2)


@dataclass(frozen=True)
class ExpressionFlux:
    # Derivatives for normalized translation states, per hour.
    template: np.ndarray
    engaged: np.ndarray
    protein: np.ndarray
    mitochondrial: float
    starts_h: np.ndarray
    complete_h: np.ndarray
    residues_s: float
    growth: float
    net_mass_h: float
    produced_pg_h: float
    degraded_pg_h: float
    mass_pg: float
    free: float
    total: float
    packed: float
    retired_h: np.ndarray


class Program:
    """A balanced reference translated into a finite initiation model.

    For each cohort i, E0 = synthesis chains/s × length / speed. Choose
    a loading rate to replace completions, dilution and ribosomal turnover
    under basal conditions. Rates depend on accessible vacant mRNA sites
    and free particles. Translation and growth then respond to the current
    stocks without instantaneously resetting completed protein to target.
    """

    def __init__(
        self,
        c=Context(),
        config=ExpressionConfig(),
        *,
        extra=(),
        active_overrides=(),
        copy_targets=(),
        template_tpm=(),
        fallback_template=None,
    ):
        self.c, self.config = c, config
        genes = GENES + tuple(g for g, _ in extra)
        names = genes + (RIBOSOME, *OTHER)
        self.genes, self.names = genes, names
        self.accessions = {**ID, **dict(extra)}
        self.r = names.index(RIBOSOME)
        v = cohorts(extra)
        self.length = np.array([v[g].length for g in names])
        self.intrinsic = np.array([v[g].intrinsic for g in names])
        if config.mitochondrial_turnover:
            for i, g in enumerate(genes):
                if g in DELIVERED:
                    self.intrinsic[i] *= MITO_RATE_FACTOR
        self.chains = np.array([v[g].chains for g in names]) * c.size_scale
        self.mass = np.array([v[g].mass_pg for g in names]) * c.size_scale
        # Reallocate any scenario-specific protein mass from the unassigned
        # complement BEFORE computing synthesis, degradation or ribosome use.
        # Absolute targets refer to the 250 pg reference.
        if len(dict(copy_targets)) != len(copy_targets):
            raise ValueError("Specify each protein copy target once")
        for name, count in copy_targets:
            if name not in genes or not math.isfinite(count) or count <= 0.0:
                raise ValueError("Invalid protein copy target")
            i, j = names.index(name), names.index("unassigned")
            ratio = count * c.size_scale / self.chains[i]
            bulk = 1.0 - (ratio - 1.0) * self.mass[i] / self.mass[j]
            if bulk <= 0:
                raise ValueError("Protein targets exhaust unassigned mass")
            self.chains[i] *= ratio
            self.mass[i] *= ratio
            self.chains[j] *= bulk
            self.mass[j] *= bulk
        self.codons = np.array([v[g].codons for g in names])
        self.mt = v[MITO]
        self.mt_mass = self.mt.mass_pg * c.size_scale
        self.mt_residues = self.mt.residues * c.size_scale
        self.reference_birth = self.intrinsic + BASE_GROWTH
        self.budget_h = self.chains * self.reference_birth
        self.velocity = config.speed_aa_s * 3600.0 / self.length
        self.occupied = self.budget_h / self.velocity
        self.particles = reference_ribosomes() * config.ribosome_scale * c.size_scale
        self.free = self.particles - self.occupied.sum()
        self.templates = np.empty(len(names))
        self.rna_loss = np.empty(len(names))
        fallback = json.loads((INPUTS / "transcripts/settings.json").read_text())
        median_loss = max(0.0, fallback["median_fallback_h_inv"] - BASE_GROWTH)
        alternatives = dict(template_tpm)
        if set(alternatives) - set(genes):
            raise ValueError("Alternative RNA estimates require a matched explicit protein")
        for i, g in enumerate(genes):
            r = template_stock(g, total_mrna=config.total_mrna * c.size_scale)
            if r is None and fallback_template is not None:
                r = fallback_template(g, total_mrna=config.total_mrna * c.size_scale)
            if g in alternatives:
                # An exact gene entry in a second HeLa series where the
                # first series grouped several gene products. Keep the
                # same finite template total and median loss convention.
                if r is not None and math.isclose(r["total_templates"], alternatives[g] * config.total_mrna * c.size_scale / 1e6):
                    self.templates[i] = r["total_templates"]
                    self.rna_loss[i] = r["loss_h_inv"]
                    continue
                if r is not None or not 0 < alternatives[g] < 1e6:
                    raise ValueError(f"Conflicting or invalid transcript prior for {g}")
                self.templates[i] = alternatives[g] * config.total_mrna * c.size_scale / 1e6
                self.rna_loss[i] = median_loss
                continue
            if r is None:
                raise ValueError(f"Missing transcript for {g}")
            self.templates[i] = r["total_templates"]
            self.rna_loss[i] = r["loss_h_inv"]
        rest = slice(len(genes), None)
        remaining = config.total_mrna * c.size_scale - self.templates[: len(genes)].sum()
        self.templates[rest] = remaining * self.budget_h[rest] / self.budget_h[rest].sum()
        self.rna_loss[rest] = median_loss
        eligible = dict(active_overrides)
        self.active = np.array([eligible.get(g, config.active_fraction) for g in names])
        if (
            not np.all(np.isfinite(self.active))
            or (self.active <= 0.0).any()
            or (self.active > 1.0).any()
            or set(eligible) - set(genes)
        ):
            raise ValueError("Use a valid active fraction per expressed template cohort")
        self.template_projection = None
        if config.template_prior != "original":
            from .template_estimate import estimate_templates

            self.templates, self.template_projection = estimate_templates(
                self, scope=config.template_prior, project=True
            )
        self.capacity = self.templates * self.active * self.length / config.spacing_aa
        if self.free <= 0 or np.any(self.capacity <= self.occupied):
            # This is a genuine incompatibility for balanced calibration. Use
            # an acute intervention in the live cell to reduce an existing pool.
            limiting = [g for g, b in zip(names, self.capacity <= self.occupied, strict=True) if b]
            raise ValueError(
                f"Reference synthesis exceeds translation capacity, spare ribosomes "
                f"{self.free:.1f}, limited by templates {limiting}"
            )
        self.vacant = self.capacity - self.occupied
        self.load = self.velocity + BASE_GROWTH + self.intrinsic[self.r]
        # Growth program is a request. Matter and energy determine realization.
        self.aim = (self.intrinsic + c.growth) / self.reference_birth
        self.messages = MessageProgram(self)
        self.initial = np.ones((3, len(names)))

    def capacity_now(self, protein, engaged, *, particles=None, recycling=0.):
        if particles is None:
            particles = self.particles * max(0.0, protein[self.r])
        return particles, particles - self.occupied @ engaged - recycling

    def demand(self, engaged, fractions, *, requested_growth=None):
        """Return unconstrained per-template completion and the total ATP client."""
        rel = relative_dwell(fractions, self.config.decoding)
        rate = np.maximum(0.0, engaged) / (1.0 + self.codons @ (rel - 1.0))
        requested = self.c.growth if requested_growth is None else requested_growth
        mt = self.mt_residues * (self.mt.intrinsic + requested) / 3600.0
        return rate, mt + (self.length * self.budget_h) @ rate / 3600.0

    def flux(
        self,
        state,
        mito,
        speed,
        availability,
        transcription,
        initiation,
        *,
        active_scale=1.0,
        decay=1.0,
        requested_growth=None,
        mitochondrial_supply=1.0,
        intrinsic=None,
        particles=None,
        recycling=0.,
        growth_ceiling=None,
        extra_retirement=None,
    ):
        """One completion releases one ribosome and makes one chain.

        Loss of one ribosomal protein cohort removes the same relative
        share of competent particles from the free and engaged pools.
        Transcription, initiation and availability are distinct controls.
        Mitochondrial chains have a separate effective translator. Both
        translators draw from the same ATP-equivalent budget.
        """
        message, engaged, protein = state
        mt_loss = self.mt.intrinsic
        requested = self.c.growth if requested_growth is None else requested_growth
        mt_input = availability * mitochondrial_supply * (mt_loss + requested)
        produced = speed * availability * self.reference_birth
        degraded = protein * (self.intrinsic if intrinsic is None else intrinsic)
        # Named normalized amounts per hour, from the same clearance
        # calculation that accounts for their recovered residues.
        if extra_retirement:
            for name, loss in extra_retirement.items():
                degraded[self.names.index(name)] += loss
        birth = produced @ self.mass + mt_input * self.mt_mass
        death = degraded @ self.mass + mito * mt_loss * self.mt_mass
        stock = protein @ self.mass + mito * self.mt_mass
        specific = (birth - death) / stock
        growth = max(0.0, specific)
        if growth_ceiling is not None:
            # Unsplittable mass remains in the live mean cell. Only actual
            # population expansion dilutes its molecules and complexes.
            growth = min(growth, growth_ceiling)
        dprotein = produced - degraded - growth * protein
        dmito = mt_input - (mt_loss + growth) * mito
        dm = self.messages.rates(message, growth, transcription, decay).dmessage
        total, free = self.capacity_now(protein, engaged, particles=particles, recycling=recycling)
        starts, space = self.messages.loading(message, engaged, free, initiation, active_scale)
        # Only turnover and dilution of particles interrupt a committed cohort.
        de = (
            starts
            - speed * availability * self.velocity
            - (growth + self.intrinsic[self.r]) * engaged
        )
        demand = ((produced * self.chains) @ self.length + mt_input * self.mt_residues) / 3600.0
        return ExpressionFlux(
            dm,
            de,
            dprotein,
            dmito,
            starts * self.occupied,
            produced * self.chains,
            demand,
            growth,
            specific,
            birth,
            death,
            stock,
            free,
            total,
            float((self.occupied * engaged).sum() / space.sum()) if space.sum() > 0 else 0.0,
            degraded * self.chains,
        )


def polysomal_fraction(program, message, engaged, protein, active_scale=1.0, law="sites", *, particles=None):
    """Predicted fraction of ribosomes carried by messages with >=2 particles.

    Count particles rather than messages. Under independent occupancy, the
    probability of no *other* ribosome on a tagged ribosome's message is
    (1-p)^(L/spacing-1) for finite slots, or exp(-E/M) for Poisson loading.
    Domain is a well-mixed tractable cohort, not an optical model of a
    sucrose gradient. A free pair of subunits has the same combined weight
    here as one engaged particle. Both assumptions affect the level.
    """
    total, _ = program.capacity_now(protein, engaged, particles=particles)
    n = np.maximum(0.0, program.occupied * engaged)
    active = program.templates * program.active * active_scale * message
    if total <= 0 or np.any((active <= 0) & (n > 1e-7)):
        raise ValueError("No defined occupancy without particles and templates")
    mean = np.divide(n, active, out=np.zeros_like(n), where=active > 0)
    if law == "sites":
        sites = np.maximum(1.0, program.length / program.config.spacing_aa)
        solo = np.maximum(0.0, 1.0 - mean / sites) ** (sites - 1.0)
    elif law == "poisson":
        solo = np.exp(-mean)
    else:
        raise ValueError(law)
    return float(n @ (1.0 - solo) / total)
