"""Sparse Newton matrices for the expanded HeLa expression program.

The physical derivative is always Cell.rhs. This module changes coordinates
inside BDF and supplies an inexact Jacobian for its Newton iterations. All
fluxes, competition, ATP and growth are reevaluated in the full derivative
until convergence. There is no independent stepping or frozen cell state.

The free ribosome pool couples every initiation to every occupied cohort.
Use free particles in place of the functional ribosome stock during integration.
This invertible linear change turns that dense block into one row and one
column. Recover the original total for *every* evaluation and on output.

Thousands of transcript cohorts also compete for Pol II. Store the
total engaged count in place of one of their elongating counts. A
perturbation of that coordinate measures the *whole* feedback of
polymerase occupancy on recruitment, substrates and supply.
"""

import numpy as np
from scipy.sparse import coo_matrix

from .cell import ADAPTED, BIO, ENERGY, FUEL, LOWER, MT, POS, Q
from . import clearance


class Columns:
    """Collect vector-valued partials in sparse triplet form."""

    def __init__(self, n):
        self.n = n
        self.items = []

    def add(self, row, col, values):
        rows, cols, data = np.broadcast_arrays(row, col, values)
        self.items.append((rows.ravel(), cols.ravel(), data.ravel()))

    def matrix(self):
        i, j, v = (np.concatenate(a) for a in zip(*self.items))
        result = coo_matrix((v, (i, j)), shape=(self.n, self.n)).tocsc()
        result.eliminate_zeros()
        return result


class Sparse:
    def __init__(self, cell, evaluate):
        self.cell = cell
        self.b = b = cell.program
        self.link = link = cell.coupling
        self.evaluate = evaluate
        self.msg, self.busy, self.protein = cell.phase_indices
        self.free = self.protein[b.r]
        self.fraction = b.occupied / b.free
        self.total = b.particles / b.free
        if link.has_signal:
            # The 80S stock in U replaces the normalized protein proxy.
            # Its dilution and loss hazards match those of the RP cohort.
            self.free = link.ribosomes.stop - 1
            self.total = b.c.copies_per_u / b.free
        self.linearizations = 0
        self.index = ids = np.arange(cell.size)
        self.engaged = None
        # Core finite differences retain the joint stiff chemical response.
        # Cumulative ledgers have no influence unless the medium is finite.
        core = [MT, *ids[ENERGY], *ids[Q][:15], Q.stop - 1, *range(Q.stop, Q.stop+6),
                *ids[BIO][:4], *ids[LOWER], *ids[FUEL][:2], self.free]
        if cell.config.finite_glucose:
            core.append(POS["glucose_net_pmol"])
        if cell.config.finite_organic_acids:
            core.extend([POS["lactate_out_pmol"], BIO.start + 4])
        if cell.config.fuel.finite:
            core.append(FUEL.start + 2)
        if cell.config.adaptation is not None:
            core.append(ADAPTED)
        if cell.immature_index is not None:
            core.append(cell.immature_index)
        if cell.transit_slice is not None:
            core.extend(ids[cell.transit_slice])
        if link.has_signal:
            selected = np.zeros(cell.size, dtype=bool)
            core.append(FUEL.start + 4)  # well NH4 is now a reversible boundary
            selected[link.span] = True
            for section in (link.cargo, link.rna, link.decapping, link.cost,
                            link.ppp_out, link.hbp_out, link.glu_to_gsh, link.adenine_exchange,
                            link.nitrogen_accounts, link.paired):
                selected[section] = False
            self.marked = ids[link.acetyl][link.nta.client_slice]
            selected[self.marked] = False
            self.glycan = ids[link.glycans][link.er.client_slice]
            selected[self.glycan] = False
            # Paused and both elongating stages hold polymerase. Recover
            # a large positive final-stage stock by difference to avoid
            # taking a small reporter as the dependent variable.
            chains = ids[link.rna].reshape(link.nucleus._shape)
            self.engaged = chains[:, :3].ravel()
            self.pivot = chains[cell.start[chains[:, 2]].argmax(), 2]
            selected[self.pivot] = True
            core.extend(np.flatnonzero(selected))
        if link.enabled:
            # One independent block per oligomer. Perturb the j-th
            # precursor or particle of all blocks in one evaluation.
            d = link.routes
            grouped = {}
            for i in d.homomers:
                rows = np.flatnonzero(d.owner == i)
                entries = np.r_[np.flatnonzero(d.waits == i), d.wait_count + rows]
                for j, k in enumerate(entries):
                    grouped.setdefault(j, []).append((rows, k))
            self.assembly_columns = []
            for group in grouped.values():
                changed = np.array([col for _, col in group])
                rows = np.concatenate([indices for indices, _ in group])
                owners = np.repeat(changed, [len(indices) for indices, _ in group])
                self.assembly_columns.append((changed, rows, owners))
        self.core = np.unique(core)

    def pack(self, x):
        y = x.copy()
        y[self.free] = self.total * x[self.free] - self.fraction @ x[self.busy]
        if self.link.has_signal:
            y[self.free] -= x[self.link.recycling].sum(axis=0) / self.b.free
            y[self.pivot] = x[self.engaged].sum(axis=0)
        return y

    def unpack(self, y):
        x = y.copy()
        held = y[self.link.recycling].sum(axis=0) / self.b.free if self.link.has_signal else 0.
        x[self.free] = (y[self.free] + self.fraction @ y[self.busy] + held) / self.total
        if self.engaged is not None:
            x[self.pivot] = 0.
            x[self.pivot] = y[self.pivot] - x[self.engaged].sum(axis=0)
        return x

    def fun(self, t, y, u):
        return self.pack(self.evaluate(t, self.unpack(y), u))

    def jac(self, t, y, u):
        self.linearizations += 1
        c = Columns(len(y))
        x = self.unpack(y)
        info = {}
        base = self.pack(self.evaluate(t, x, u, linear=info))
        for j in self.core:
            work = y.copy()
            work[j] += 1.e-7 * max(1.e-3, abs(y[j]))
            diff = self.fun(t, work, u) - base
            index = np.flatnonzero(diff)
            c.add(index, j, diff[index] / (work[j] - y[j]))
        self.expression(c, x, u, info)
        if self.link.enabled:
            self.delivery(c, x, info)
        if self.link.has_signal:
            self.binding(c, x, u, info)
            local = Columns(len(y))
            self.messages(local, x, info)
            self.change_basis(c, local.matrix())
        return c.matrix()

    def change_basis(self, c, local):
        """Transform RNA-local slopes while holding total engagement fixed.

        The column of the total itself is already in the core finite
        differences. For each other engaged input j the physical change
        is +1 at j, -1 at the pivot. Its effect on the new total row
        is the sum of all three stages' derivatives across transcripts.
        """
        p, engaged = self.pivot, self.engaged
        terms = local.tocoo()
        keep = (terms.row != p) & (terms.col != p)
        c.add(terms.row[keep], terms.col[keep], terms.data[keep])
        summed = np.asarray(local[engaged].sum(axis=0)).ravel()
        summed[engaged] -= summed[p]
        valid = np.flatnonzero(summed)
        c.add(p, valid, summed[valid])
        substitute = local.getcol(p).tocoo()
        others = engaged[engaged != p]
        for row, value in zip(substitute.row, substitute.data, strict=True):
            if row != p:
                c.add(row, others, -value)

    def binding(self, c, x, u, info):
        """Two-chain slopes at current free partners and retirement hazards."""
        link = self.link
        q = link.pairs
        where = self.index[link.paired]
        ready = info["ready"]
        c.add(where, where, -q.loss(ready.intrinsic) - info["growth"])
        available = np.maximum(0., ready.pairing.free_u)
        factors = u.activity[q.indices] * (available > 0.)
        left, right = q.left, q.right
        a = (available * factors)[left]
        b = (available * factors)[right]
        common = q.on / (1. + q.saturation * (a + b)) ** 2
        da = common * b * (1. + q.saturation * b) * factors[left]
        db = common * a * (1. + q.saturation * a) * factors[right]
        # A homodimer uses two chains. Both sides contribute also when
        # they address the same pair, so keep duplicate COO entries.
        for species, slope in ((left, da), (right, db)):
            for source in (left, right):
                rows, columns = np.nonzero(species[:, None] == source)
                c.add(where[rows], where[columns], -slope[rows])

    def expression(self, c, x, u, info):
        # Local loading, runoff, completion, degradation and dilution.
        # Freeze only slow turns through aggregate growth and demand in
        # these columns. Rates in the BDF residual remain fully coupled.
        b = self.b
        m, e, p = self.msg, self.busy, self.protein
        g, free = info["growth"], info["free"]
        available = b.capacity * u.condition.template_activity
        vacant = available * x[m] > b.occupied * x[e]
        load = (b.load * b.aim * info["initiate"] * max(0., free) / b.free) / b.vacant
        enter = load * available * vacant
        leave = load * b.occupied * vacant + info["speed"] * b.velocity
        produce = info["speed"] * b.reference_birth
        c.add(m, m, -g - b.rna_loss * info["decay"])
        c.add(e, m, enter)
        c.add(e, e, -leave - (g + b.intrinsic[b.r]))
        keep = p != self.free
        c.add(p[keep], e[keep], produce[keep])
        loss = info["ready"].intrinsic if self.link.has_signal else b.intrinsic
        c.add(p[keep], p[keep], -g - loss[keep])
        # Free = particles - all engaged. Shared dilution/retirement
        # of total and engaged cancels from dFree/dEngaged.
        c.add(self.free, m, -self.fraction * enter)
        link = self.link
        if not link.has_signal:
            c.add(self.free, e, self.fraction * leave)
            c.add(self.free, e[b.r], self.total * produce[b.r])
        if link.has_signal:
            # Each completion moves into a post-termination state. Only
            # recycling returns it to the initiation pool.
            c.add(self.free, e, self.fraction * (leave - info["speed"] * b.velocity))
            c.add(link.recycling.start, e, info["speed"] * b.budget_h)
            power = b.length * b.budget_h * info["speed"] / 602214076.
            shares = link.amino.residue_fractions
            for i in range(2):
                c.add(link.aa.start + 2 + i, e, -power * shares[:, i])
            first = link.charged.start + link.charging.charged_start
            # Derivatives wrt engaged cohorts share the same completion
            # column. Use the local diagonals for marked chain turnover.
            for i, weight in enumerate(link.charging.fractions.T):
                c.add(first + i, e, -power * weight)
            c.add(self.marked, self.marked, -g - loss[link.nta.indices])
            c.add(self.glycan, self.glycan, -g - loss[link.er.indices])

    def delivery(self, c, x, info):
        link = self.link
        d = link.routes
        g = info["growth"]
        cols = self.index[link.cargo]
        waiting = cols[:d.wait_count]
        c.add(waiting, waiting, -d.rates - g - d.intrinsic[d.waits])
        c.add(waiting[d.following], waiting[d.following-1], d.rates[d.following-1])
        idx = d.indices[d.clients]
        c.add(waiting[d.heads], self.busy[idx], info["speed"][idx] * self.b.budget_h[idx] / d.u)
        # Homomers are independent given the delivered totals. Differentiate
        # their actual pairing law by stage, perturbing each protein in a
        # separate row block simultaneously. A precursor particle appears
        # with its full chain multiplicity in the free-chain remainder.
        if not len(d.final):
            return
        raw = x[link.cargo]
        totals = info["totals"][d.indices]
        def association(z, total):
            return d.flux(z, d.partition(z, total), info["complete"][d.indices], g)[d.wait_count:]
        baseline = association(raw, totals)
        rows = cols[d.wait_count:]
        step = np.maximum(1e-6, totals) * 1e-7
        offsets = step[np.r_[d.waits, d.owner]]
        for changed, local, sources in self.assembly_columns:
            value = raw.copy()
            value[changed] += offsets[changed]
            delta = association(value, totals) - baseline
            c.add(rows[local], cols[sources], delta[local] / offsets[sources])
        slope = (association(raw, totals + step) - baseline) / step[d.owner]
        c.add(rows, self.protein[d.indices[d.owner]], slope * d.totals[d.owner])

    def messages(self, c, x, info):
        link = self.link
        g = info["growth"]
        n, ready = link.nucleus, info["ready"]
        # Transit within one transcript. The free export pair count is
        # fixed for this linearization only. Use the actual rates, including
        # the terminal processing split. Growth dilutes every stage.
        rows = self.index[link.rna].reshape(n._shape).T
        p, first, last, precursor, processing, mature, bound = rows
        _, _, _, _, occupied, free, channels = ready.export
        pairs = ready.export[3]
        passage = channels * n._passage_h * (min(1., pairs / occupied) if occupied else 1.)
        capture = n._capture_per_pair_h * free
        parallel = channels * n._parallel_h
        c.add(rows, rows, -g - n._loss_h[:, None] * ready.exosome.nuclear_relative)
        machinery = ready.nuclear
        pause = n._pause_h * machinery.pause_drive * machinery.pol_served
        advance = n._advance_h * machinery.pol_served
        handle = n._precursor_h * np.where(n._occupied, machinery.recognition_drive * machinery.u2_drive, 1.)
        resolve = n._process_h * machinery.u2_served
        c.add(p, p, -pause)
        c.add(first, p, n._two_lags * pause)
        c.add(first, first, -advance)
        c.add(last, p, (~n._two_lags) * pause)
        c.add(last, first, advance)
        c.add(last, last, -advance)
        c.add(precursor, last, (1.-n._early_fraction) * advance)
        c.add(precursor, precursor, -handle)
        c.add(processing, precursor, n._occupied * handle)
        c.add(processing, processing, -resolve)
        c.add(mature, last, n._early_fraction * advance)
        c.add(mature, precursor, (~n._occupied) * handle)
        c.add(mature, processing, resolve)
        c.add(mature, mature, -capture - parallel)
        c.add(bound, mature, capture)
        c.add(bound, bound, -passage)
        c.add(self.msg[n.indices], bound, passage / self.b.templates[n.indices])
        c.add(self.msg[n.indices], mature, parallel / self.b.templates[n.indices])
        # DCP2/EDC4 then XRN1. Use the shared free-site availability of
        # the current state. Dissociation after acute inhibition is slow.
        h, occ = link.clearance, ready.occupancy
        rows = self.index[link.decapping].reshape(4, -1)
        capture = clearance.ENCOUNTER_H * occ.free_dcp2 / h.ref_free_dcp2
        digest = clearance.ENCOUNTER_H * occ.free_xrn1 / h.ref_free_xrn1
        c.add(rows, rows, -g)
        for i, rate in enumerate((capture, h.kdec, digest, h.kx)):
            c.add(rows[i], rows[i], -rate)
            if i < 3:
                c.add(rows[i+1], rows[i], rate)
        loss = self.b.rna_loss * ready.inputs.decay * self.b.templates
        c.add(rows[0], self.msg[h.indices], loss[h.indices] * h.share * occ.free_dcp2 / h.ref_free_dcp2)
