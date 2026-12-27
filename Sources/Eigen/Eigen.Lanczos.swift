internal import Threefry

extension Eigen {
    @usableFromInline
    internal struct Lanczos<Scalar: BinaryFloatingPoint> {
        @usableFromInline let a: Sparse.Symmetric<Scalar>
        @usableFromInline let b: Sparse.Symmetric<Scalar>
        @usableFromInline let options: Eigen.Pencil<Scalar>.Options
        @usableFromInline let order: Int
        @usableFromInline let least: Scalar
        @usableFromInline var elimination: Sparse.Elimination? = nil
        @usableFromInline let normA: Scalar
        @usableFromInline let normB: Scalar
        @usableFromInline var found: [Eigen.Pair<Scalar>] = []
        @usableFromInline var stream: UInt64 = 0

        @inlinable
        init(pencil: Eigen.Pencil<Scalar>, options: Eigen.Pencil<Scalar>.Options) throws(Eigen.Error) {
            self.a = pencil.a
            self.b = pencil.b
            self.options = options
            let diagonal = pencil.a.diagonal
            var least = Scalar.infinity
            for (stiffness, mass) in zip(diagonal, pencil.b.diagonal) {
                guard mass > 0 else { throw .shift }
                least = Swift.min(least, stiffness / mass)
            }
            self.order = diagonal.count
            self.least = least
            self.normA = pencil.a.norm
            self.normB = pencil.b.norm
        }
    }
}

extension Eigen.Lanczos {
    @inlinable
    mutating func factor(_ shift: Scalar) throws(Eigen.Error) -> (shift: Scalar, factorization: Sparse.Symmetric<Scalar>.Factorization) {
        var sigma = shift
        let scale = Swift.max(normA / Swift.max(normB, Scalar.leastNormalMagnitude), Scalar.leastNormalMagnitude)
        var attempt = 0
        while attempt < 8 {
            do throws(Sparse.Error) {
                let matrix = try a.adding(b, scaledBy: -sigma)
                let elimination = self.elimination ?? Sparse.Elimination(matrix.pattern)
                self.elimination = elimination
                return (sigma, try Sparse.Symmetric<Scalar>.Factorization(matrix, elimination: elimination))
            } catch {
                sigma += Scalar(attempt + 1) * Scalar.ulpOfOne.squareRoot() * Swift.max(sigma.magnitude, scale) * 1e-3
            }
            attempt += 1
        }
        throw .shift
    }

    @inlinable
    mutating func start() throws(Eigen.Error) -> (shift: Scalar, factorization: Sparse.Symmetric<Scalar>.Factorization) {
        let scale = normA / normB
        var shift = options.shift ?? Swift.min(least + least, 0)
        let growth: Scalar = 9
        var round = 0
        while round < 64 {
            let found = try factor(shift)
            if found.factorization.inertia.negative == 0 { return found }
            shift = found.shift - Swift.max(found.shift.magnitude, scale * Scalar.ulpOfOne) * growth
            round += 1
        }
        throw .shift
    }

    @inlinable
    mutating func lowest(_ count: Int) throws(Eigen.Error) -> [Eigen.Pair<Scalar>] {
        var (sigma, factorization) = try start()
        var bound = sigma
        var verified = 0
        var reach: Scalar = 0
        var missing = 0
        var stalled = 0
        var check: (shift: Scalar, negative: Int)? = nil
        let separation = options.tolerance.squareRoot()
        while verified < count {
            let nearby = found.filter { ($0.value - sigma).magnitude <= reach }
            let wanted = Swift.max(Swift.max(count - found.count, missing), 1)
            let size =
                options.basis.map { Swift.max(Int(clamping: $0), 1) }
                ?? Swift.max(2 * Swift.min(wanted, 140) + 20, 40) << Swift.min(stalled, 6)
            let run = self.run(
                shift: sigma,
                factorization: factorization,
                nearby: nearby.map(\.vector),
                bound: bound,
                wanted: wanted,
                size: Swift.max(Swift.min(size, order - found.count), 1)
            )
            for pair in run.accepted {
                accept(pair, separation: separation)
                reach = Swift.max(reach, (pair.value - sigma).magnitude)
            }
            let unconverged = run.unconverged.min() ?? Scalar.infinity
            let above = found.map(\.value).filter { $0 >= bound }.sorted() + [unconverged]
            var settled: (low: Scalar, high: Scalar)? = nil
            for (low, high) in zip(above, above.dropFirst()) where low < unconverged {
                if !high.isFinite || high - low > separation * Swift.max(low.magnitude, high.magnitude) { settled = (low, high) }
            }
            var next: (shift: Scalar, factorization: Sparse.Symmetric<Scalar>.Factorization)? = nil
            if let (low, high) = settled {
                let step = high.isFinite ? high - low : Swift.max(low - bound, low.magnitude * separation)
                let candidate = low + step / 2
                if check?.shift != candidate {
                    let shifted = try factor(candidate)
                    next = shifted
                    check = (shifted.shift, shifted.factorization.inertia.negative)
                }
            }
            guard let (shift, negative) = check else {
                guard stalled != 24 else { throw .incomplete }
                stalled &+= 1
                continue
            }
            let below = found.count { $0.value <= shift }
            if negative == below {
                bound = shift
                verified = below
                missing = 0
                stalled = 0
                check = nil
            } else {
                guard stalled != 24 else { throw .incomplete }
                missing = Swift.max(negative &- below, 0)
                stalled &+= 1
            }
            if stalled % 3 == 0 {
                (sigma, factorization) = if let next { next } else { try factor(shift) }
                reach = 0
            }
        }
        return Array(found.sorted { $0.value < $1.value }.prefix(count))
    }

    @inlinable
    mutating func accept(_ pair: Eigen.Pair<Scalar>, separation: Scalar) {
        let close = found.filter {
            ($0.value - pair.value).magnitude <= separation * Swift.max(pair.value.magnitude, $0.value.magnitude)
        }
        if close.isEmpty {
            found.append(pair)
            return
        }
        let vectors = close.map(\.vector)
        var x = pair.vector
        let bx = b.applied(to: x)
        Self.add(&x, -1, vectors, Self.products(vectors, bx))
        let length = Self.dot(x, bx).squareRoot()
        guard length.rounded() == 1 else { return }
        Self.scale(&x, by: 1 / length)
        if residual(pair.value, x) { found.append(Eigen.Pair(value: pair.value, vector: x)) }
    }

    @inlinable
    func residual(_ value: Scalar, _ x: [Scalar]) -> Bool {
        var sum: Scalar = 0
        for (stiffness, mass) in zip(a.applied(to: x), b.applied(to: x)) {
            let r = stiffness - value * mass
            sum += r * r
        }
        return sum.squareRoot() <= options.tolerance * (normA + value.magnitude * normB) * Self.dot(x, x).squareRoot()
    }
}

extension Eigen.Lanczos {
    @inlinable
    mutating func run(
        shift: Scalar,
        factorization: Sparse.Symmetric<Scalar>.Factorization,
        nearby: [[Scalar]],
        bound: Scalar,
        wanted: Int,
        size: Int
    ) -> Run {
        let tolerance = options.tolerance
        stream += 1
        var w = Self.random(count: order, seed: options.seed, stream: stream)
        var q = w
        var known = found.map(\.vector)
        var basis: [[Scalar]] = []
        basis.reserveCapacity(size)
        var alphas: [Scalar] = []
        var betas: [Scalar] = []
        var alpha: Scalar = 0
        var beta: Scalar = 0
        while true {
            b.apply(to: w, into: &q)
            orthogonalize(&w, &q, against: known, basis)
            beta = Self.dot(w, q).squareRoot()
            if !(beta > Scalar.ulpOfOne * alpha.magnitude) {
                beta = 0
                break
            }
            if basis.count >= size { break }
            if basis.count >= wanted && basis.count % 10 == 0 {
                let estimate = Eigen.Tridiagonal.columns(diagonal: alphas, subdiagonal: Array(betas.dropFirst()), vectors: false)
                let converged = estimate.count { column in
                    (beta * column.last).magnitude <= tolerance * column.value.magnitude && shift + 1 / column.value >= bound
                }
                if converged >= wanted { break }
            }
            betas.append(beta)
            Self.scale(&w, by: 1 / beta)
            Self.scale(&q, by: 1 / beta)
            basis.append(w)
            factorization.solve(q, into: &w)
            alpha = Self.dot(w, q)
            alphas.append(alpha)
            known = nearby
        }
        var accepted: [Eigen.Pair<Scalar>] = []
        var unconverged: [Scalar] = []
        let slack: Scalar = 10
        for ritz in Eigen.Tridiagonal.columns(diagonal: alphas, subdiagonal: Array(betas.dropFirst()), vectors: true) {
            let value = shift + 1 / ritz.value
            guard value >= bound, value.isFinite else { continue }
            let isNear = (beta * ritz.last).magnitude <= slack * tolerance * ritz.value.magnitude
            if isNear, let pair = pair(value, basis, ritz.vector) {
                accepted.append(pair)
            } else {
                unconverged.append(value)
            }
        }
        return Run(accepted: accepted, unconverged: unconverged)
    }

    @inlinable
    func pair(_ value: Scalar, _ basis: [[Scalar]], _ factors: [Scalar]) -> Eigen.Pair<Scalar>? {
        var x = [Scalar](repeating: 0, count: order)
        Self.add(&x, 1, basis, factors)
        return residual(value, x) ? Eigen.Pair(value: value, vector: x) : nil
    }

    @inlinable
    func orthogonalize(_ w: inout [Scalar], _ q: inout [Scalar], against known: [[Scalar]], _ basis: [[Scalar]]) {
        var round = 0
        while round < 2 {
            let overlaps = Self.products(known, q)
            let coefficients = Self.products(basis, q)
            Self.add(&w, -1, known, overlaps)
            Self.add(&w, -1, basis, coefficients)
            b.apply(to: w, into: &q)
            round += 1
        }
    }

    @usableFromInline
    static func random(count: Int, seed: UInt64, stream: UInt64) -> [Scalar] {
        let key = Threefry.Key(seed: seed)
        let half: Scalar = 0.5
        return (0..<count).map { index in
            let centred = Threefry.unit(key: key, stream: stream, index: UInt64(index), as: Scalar.self) - half
            return centred + centred
        }
    }
}

extension Eigen.Lanczos {
    @inlinable
    static func product(_ matrix: Sparse.Symmetric<Scalar>, _ x: [Scalar]) throws(Eigen.Error) -> [Scalar] {
        do throws(Sparse.Error) {
            return try matrix.applied(to: x)
        } catch {
            throw .order
        }
    }

    @inlinable
    static func multiply(_ matrix: Sparse.Symmetric<Scalar>, _ x: [Scalar], into y: inout [Scalar]) throws(Eigen.Error) {
        do throws(Sparse.Error) {
            try matrix.apply(to: x, into: &y)
        } catch {
            throw .order
        }
    }

    @inlinable
    static func dot(_ x: [Scalar], _ y: [Scalar]) -> Scalar {
        let x = x.span
        let y = y.span
        var s0 = Scalar.nan
        var s1: Scalar = 0
        var s2: Scalar = 0
        var s3: Scalar = 0
        if x.count == y.count {
            s0 = 0
            var last = 3
            while last < x.count {
                unsafe s0 += x[unchecked: last - 3] * y[unchecked: last - 3]
                unsafe s1 += x[unchecked: last - 2] * y[unchecked: last - 2]
                unsafe s2 += x[unchecked: last - 1] * y[unchecked: last - 1]
                unsafe s3 += x[unchecked: last] * y[unchecked: last]
                last += 4
            }
            var index = last - 3
            while index < x.count {
                unsafe s0 += x[unchecked: index] * y[unchecked: index]
                index += 1
            }
        }
        return (s0 + s1) + (s2 + s3)
    }

    @inlinable
    static func scale(_ x: inout [Scalar], by factor: Scalar) {
        x.withUnsafeMutableBufferPointer { x in
            var index = 0
            while index < x.count {
                unsafe x[index] *= factor
                index += 1
            }
        }
    }

    @inlinable
    static func products(_ columns: [[Scalar]], _ q: [Scalar]) -> [Scalar] {
        var result: [Scalar] = []
        result.reserveCapacity(columns.count)
        var last = 3
        while last < columns.count {
            let four = products(columns[last - 3], columns[last - 2], columns[last - 1], columns[last], q)
            result.append(four.0)
            result.append(four.1)
            result.append(four.2)
            result.append(four.3)
            last += 4
        }
        var column = last - 3
        while column < columns.count {
            result.append(dot(columns[column], q))
            column += 1
        }
        return result
    }

    @inlinable
    static func products(
        _ a: [Scalar],
        _ b: [Scalar],
        _ c: [Scalar],
        _ d: [Scalar],
        _ q: [Scalar]
    ) -> (Scalar, Scalar, Scalar, Scalar) {
        let a = a.span
        let b = b.span
        let c = c.span
        let d = d.span
        let q = q.span
        var (sa, sb, sc, sd) = (Scalar.nan, Scalar.nan, Scalar.nan, Scalar.nan)
        if a.count == q.count && b.count == q.count && c.count == q.count && d.count == q.count {
            (sa, sb, sc, sd) = (0, 0, 0, 0)
            var row = 0
            while row < q.count {
                let x = unsafe q[unchecked: row]
                unsafe sa += a[unchecked: row] * x
                unsafe sb += b[unchecked: row] * x
                unsafe sc += c[unchecked: row] * x
                unsafe sd += d[unchecked: row] * x
                row += 1
            }
        }
        return (sa, sb, sc, sd)
    }

    @inlinable
    static func add(_ w: inout [Scalar], _ sign: Scalar, _ columns: [[Scalar]], _ factors: [Scalar]) {
        precondition(columns.count == factors.count, "a factor for each vector")
        var last = 3
        while last < columns.count {
            add(
                &w,
                (sign * factors[last - 3], sign * factors[last - 2], sign * factors[last - 1], sign * factors[last]),
                columns[last - 3],
                columns[last - 2],
                columns[last - 1],
                columns[last]
            )
            last += 4
        }
        var column = last - 3
        while column < columns.count {
            add(&w, sign * factors[column], columns[column])
            column += 1
        }
    }

    @inlinable
    static func add(
        _ w: inout [Scalar],
        _ factors: (Scalar, Scalar, Scalar, Scalar),
        _ a: [Scalar],
        _ b: [Scalar],
        _ c: [Scalar],
        _ d: [Scalar]
    ) {
        let a = a.span
        let b = b.span
        let c = c.span
        let d = d.span
        var w = w.mutableSpan
        let (fa, fb, fc, fd) = factors
        if a.count == w.count && b.count == w.count && c.count == w.count && d.count == w.count {
            var row = 0
            while row < w.count {
                unsafe w[unchecked: row] += fa * a[unchecked: row] + fb * b[unchecked: row] + fc * c[unchecked: row] + fd * d[unchecked: row]
                row += 1
            }
        }
    }

    @inlinable
    static func add(_ w: inout [Scalar], _ factor: Scalar, _ x: [Scalar]) {
        let x = x.span
        var w = w.mutableSpan
        if x.count == w.count {
            var row = 0
            while row < w.count {
                unsafe w[unchecked: row] += factor * x[unchecked: row]
                row += 1
            }
        }
    }
}
