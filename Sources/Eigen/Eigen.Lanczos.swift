internal import Threefry

extension Eigen {
    @usableFromInline
    internal struct Lanczos<Scalar: BinaryFloatingPoint> {
        @usableFromInline let a: Sparse.Symmetric<Scalar>
        @usableFromInline let b: Sparse.Symmetric<Scalar>
        @usableFromInline let options: Eigen.Pencil<Scalar>.Options
        @usableFromInline let order: Int
        @usableFromInline let elimination: Sparse.Elimination
        @usableFromInline let normA: Scalar
        @usableFromInline let normB: Scalar
        @usableFromInline var values: [Scalar] = []
        @usableFromInline var vectors: [[Scalar]] = []
        @usableFromInline var stream: UInt64 = 0

        @inlinable
        init(pencil: Eigen.Pencil<Scalar>, options: Eigen.Pencil<Scalar>.Options) throws(Eigen.Error) {
            self.a = pencil.a
            self.b = pencil.b
            self.options = options
            self.order = pencil.a.order
            let union: Sparse.Symmetric<Scalar>
            do throws(Sparse.Error) {
                union = try pencil.a.adding(pencil.b, scaledBy: 0)
            } catch {
                throw .order
            }
            self.elimination = Sparse.Elimination(union.pattern)
            self.normA = pencil.a.norm
            self.normB = pencil.b.norm
        }
    }
}

extension Eigen.Lanczos {
    @inlinable
    func factor(_ shift: Scalar) throws(Eigen.Error) -> (shift: Scalar, factorization: Sparse.Symmetric<Scalar>.Factorization) {
        var sigma = shift
        let scale = Swift.max(normA / Swift.max(normB, Scalar.leastNormalMagnitude), Scalar.leastNormalMagnitude)
        var attempt = 0
        while attempt < 8 {
            do throws(Sparse.Error) {
                let matrix = try a.adding(b, scaledBy: -sigma)
                return (sigma, try Sparse.Symmetric<Scalar>.Factorization(matrix, elimination: elimination))
            } catch {
                sigma += Scalar(attempt + 1) * Scalar.ulpOfOne.squareRoot() * Swift.max(Swift.abs(sigma), scale) * 1e-3
            }
            attempt += 1
        }
        throw .shift
    }

    @inlinable
    func start() throws(Eigen.Error) -> (shift: Scalar, factorization: Sparse.Symmetric<Scalar>.Factorization) {
        let diagonalA = a.diagonal
        let diagonalB = b.diagonal
        var least = Scalar.infinity
        var index = 0
        while index < order {
            guard diagonalB[index] > 0 else { throw .shift }
            least = Swift.min(least, diagonalA[index] / diagonalB[index])
            index += 1
        }
        let scale = normA / normB
        let fallback = -scale * Scalar.ulpOfOne.squareRoot()
        var shift: Scalar
        if let given = options.shift {
            shift = given
        } else if least > 0 {
            do throws(Eigen.Error) {
                let zero = try factor(0)
                if zero.shift == 0 && zero.factorization.inertia.negative == 0 { return zero }
                shift = fallback
            } catch {
                shift = fallback
            }
        } else if least < 0 {
            shift = least * 2
        } else {
            shift = fallback
        }
        var round = 0
        while round < 64 {
            let found = try factor(shift)
            if found.factorization.inertia.negative == 0 { return found }
            shift = found.shift - Swift.max(Swift.abs(found.shift), scale * Scalar.ulpOfOne) * 9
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
        var extra = 1
        var missing = 0
        var stalled = 0
        var check: (shift: Scalar, negative: Int)? = nil
        let separation = options.tolerance.squareRoot()
        while verified < count {
            var nearby: [Int] = []
            for index in values.indices where Swift.abs(values[index] - sigma) <= reach { nearby.append(index) }
            let pending = values.reduce(0) { $1 > bound ? $0 + 1 : $0 }
            let wanted = Swift.max(count - verified - pending, missing, 1)
            let size = Swift.min(
                options.basis.map { Swift.max(Int(bitPattern: $0), 1) } ?? Swift.min(Swift.max(2 * wanted + 20, 40), 300) * extra,
                order - values.count
            )
            guard size > 0 else { throw .incomplete }
            let run = try self.run(
                shift: sigma,
                factorization: factorization,
                nearby: nearby,
                bound: bound,
                wanted: wanted,
                size: size
            )
            var accepted = 0
            for pair in run.accepted where try accept(pair.value, pair.vector, nearby: nearby, separation: separation) {
                accepted += 1
                reach = Swift.max(reach, Swift.abs(pair.value - sigma))
            }
            if accepted == 0 { extra = Swift.min(extra * 2, 64) }
            let unconverged = run.unconverged.min() ?? Scalar.infinity
            var above: [Scalar] = []
            for value in values where value > bound { above.append(value) }
            above.sort()
            above.append(unconverged)
            var settled = -1
            for index in above.indices.dropLast() where above[index] < unconverged {
                let gap = above[index + 1] - above[index]
                let scale = Swift.max(Swift.abs(above[index]), Swift.abs(above[index + 1]))
                if !above[index + 1].isFinite || gap > separation * scale { settled = index }
            }
            var next: (shift: Scalar, factorization: Sparse.Symmetric<Scalar>.Factorization)? = nil
            if settled >= 0 {
                let candidate: Scalar
                if above[settled + 1].isFinite {
                    candidate = above[settled] + (above[settled + 1] - above[settled]) / 2
                } else {
                    let step = Swift.max(above[settled] - bound, Swift.abs(above[settled]) * separation)
                    candidate = above[settled] + step / 2
                }
                if check?.shift != candidate {
                    let shifted = try factor(candidate)
                    next = shifted
                    check = (shifted.shift, shifted.factorization.inertia.negative)
                }
            }
            guard let (shift, negative) = check else {
                stalled += 1
                guard stalled <= 24 else { throw .incomplete }
                continue
            }
            let below = values.reduce(0) { $1 <= shift ? $0 + 1 : $0 }
            if negative == below {
                bound = shift
                verified = negative
                missing = 0
                stalled = 0
                if let next {
                    sigma = next.shift
                    factorization = next.factorization
                } else {
                    (sigma, factorization) = try factor(shift)
                }
                reach = 0
                check = nil
            } else {
                missing = Swift.max(negative - below, 0)
                stalled += 1
                guard stalled <= 24 else { throw .incomplete }
                if stalled % 3 == 0 {
                    if let next {
                        sigma = next.shift
                        factorization = next.factorization
                    } else {
                        (sigma, factorization) = try factor(shift)
                    }
                    reach = 0
                }
            }
        }
        let ascending = values.indices.sorted { values[$0] < values[$1] }.prefix(count)
        return ascending.map { Eigen.Pair(value: values[$0], vector: vectors[$0]) }
    }

    @inlinable
    mutating func accept(_ value: Scalar, _ vector: [Scalar], nearby: [Int], separation: Scalar) throws(Eigen.Error) -> Bool {
        var x = vector
        let close = values.indices.filter { index in
            Swift.abs(values[index] - value) <= separation * Swift.max(Swift.abs(value), Swift.abs(values[index]))
        }
        if !close.isEmpty && close.contains(where: { !nearby.contains($0) }) {
            var bx = try Self.product(b, x)
            for index in close {
                let overlap = Self.dot(vectors[index], bx)
                Self.add(&x, -overlap, vectors[index])
            }
            try Self.multiply(b, x, into: &bx)
            let length = Self.dot(x, bx).squareRoot()
            guard length > 1 / 2 else { return false }
            Self.scale(&x, by: 1 / length)
            guard try residual(value, x) else { return false }
        }
        values.append(value)
        vectors.append(x)
        return true
    }

    @inlinable
    func residual(_ value: Scalar, _ x: [Scalar]) throws(Eigen.Error) -> Bool {
        let ax = try Self.product(a, x)
        let bx = try Self.product(b, x)
        var sum: Scalar = 0
        var row = 0
        while row < order {
            let r = ax[row] - value * bx[row]
            sum += r * r
            row += 1
        }
        return sum.squareRoot() <= options.tolerance * (normA + Swift.abs(value) * normB) * Self.dot(x, x).squareRoot()
    }
}

extension Eigen.Lanczos {
    @inlinable
    mutating func run(
        shift: Scalar,
        factorization: Sparse.Symmetric<Scalar>.Factorization,
        nearby: [Int],
        bound: Scalar,
        wanted: Int,
        size: Int
    ) throws(Eigen.Error) -> Run {
        let n = order
        let tolerance = options.tolerance
        stream += 1
        var w = Self.random(count: n, seed: options.seed, stream: stream)
        var basis = [Scalar](repeating: 0, count: n * size)
        var alphas: [Scalar] = []
        var betas: [Scalar] = []
        var q = [Scalar](repeating: 0, count: n)
        try Self.multiply(b, w, into: &q)
        try orthogonalize(&w, &q, against: Array(values.indices), basis: basis, columns: 0)
        var beta = Self.dot(w, q).squareRoot()
        guard beta > 0 else { return Run(accepted: [], unconverged: []) }
        Self.scale(&w, by: 1 / beta)
        Self.scale(&q, by: 1 / beta)
        var p = q
        var steps = 0
        while steps < size {
            basis.replaceSubrange((steps * n)..<((steps + 1) * n), with: w)
            do throws(Sparse.Error) {
                try factorization.solve(p, into: &w)
            } catch {
                throw .order
            }
            let alpha = Self.dot(w, p)
            alphas.append(alpha)
            try Self.multiply(b, w, into: &q)
            try orthogonalize(&w, &q, against: nearby, basis: basis, columns: steps + 1)
            beta = Self.dot(w, q).squareRoot()
            steps += 1
            if !(beta > Scalar.ulpOfOne * Swift.abs(alpha)) {
                beta = 0
                break
            }
            betas.append(beta)
            if steps == size { break }
            Self.scale(&w, by: 1 / beta)
            Self.scale(&q, by: 1 / beta)
            p = q
            if steps >= wanted && steps % 10 == 0 {
                let estimate = Eigen.Tridiagonal.decomposed(
                    diagonal: alphas,
                    subdiagonal: Array(betas.prefix(steps - 1)),
                    rows: 1
                )
                let converged = estimate.values.indices.count { index in
                    let theta = estimate.values[index]
                    return theta != 0 && shift + 1 / theta > bound
                        && Swift.abs(beta * estimate.vectors[index]) <= tolerance * Swift.abs(theta)
                }
                if converged >= wanted { break }
            }
        }
        let ritz = Eigen.Tridiagonal.decomposed(
            diagonal: alphas,
            subdiagonal: Array(betas.prefix(steps - 1)),
            rows: steps
        )
        var accepted: [Eigen.Pair<Scalar>] = []
        var unconverged: [Scalar] = []
        var bx = [Scalar](repeating: 0, count: n)
        let candidates = ritz.values.indices.filter { ritz.values[$0] != 0 && shift + 1 / ritz.values[$0] > bound }
        for index in candidates {
            let theta = ritz.values[index]
            let value = shift + 1 / theta
            let last = ritz.vectors[index * steps + steps - 1]
            guard Swift.abs(beta * last) <= 10 * tolerance * Swift.abs(theta) else {
                unconverged.append(value)
                continue
            }
            var x = [Scalar](repeating: 0, count: n)
            Self.accumulate(&x, basis, Array(ritz.vectors[(index * steps)..<((index + 1) * steps)]))
            try Self.multiply(b, x, into: &bx)
            Self.scale(&x, by: 1 / Self.dot(x, bx).squareRoot())
            if try residual(value, x) {
                accepted.append(Eigen.Pair(value: value, vector: x))
            } else {
                unconverged.append(value)
            }
        }
        return Run(accepted: accepted, unconverged: unconverged)
    }

    @inlinable
    func orthogonalize(_ w: inout [Scalar], _ q: inout [Scalar], against indices: [Int], basis: [Scalar], columns: Int) throws(Eigen.Error) {
        var round2 = 0
        while round2 < 2 {
            let found = indices.map { Self.dot(vectors[$0], q) }
            let coefficients = Self.products(basis, columns: columns, q)
            for (position, index) in indices.enumerated() { Self.add(&w, -found[position], vectors[index]) }
            Self.accumulate(&w, basis, coefficients.map { -$0 })
            try Self.multiply(b, w, into: &q)
            round2 += 1
        }
    }

    @usableFromInline
    static func random(count: Int, seed: UInt64, stream: UInt64) -> [Scalar] {
        let key = Threefry.Key(seed: seed)
        return (0..<count).map { index in
            Threefry.unit(key: key, stream: stream, index: UInt64(index), as: Scalar.self) * 2 - 1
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
        precondition(x.count == y.count, "vectors of one length")
        return x.withUnsafeBufferPointer { x in
            y.withUnsafeBufferPointer { y in
                unsafe dot(x, from: 0, y, count: x.count)
            }
        }
    }

    @inlinable
    static func dot(_ x: UnsafeBufferPointer<Scalar>, from start: Int, _ y: UnsafeBufferPointer<Scalar>, count: Int) -> Scalar {
        var s0: Scalar = 0
        var s1: Scalar = 0
        var s2: Scalar = 0
        var s3: Scalar = 0
        var index = 0
        while index + 4 <= count {
            unsafe s0 += x[start + index] * y[index]
            unsafe s1 += x[start + index + 1] * y[index + 1]
            unsafe s2 += x[start + index + 2] * y[index + 2]
            unsafe s3 += x[start + index + 3] * y[index + 3]
            index += 4
        }
        while index < count {
            unsafe s0 += x[start + index] * y[index]
            index += 1
        }
        return (s0 + s1) + (s2 + s3)
    }

    @inlinable
    static func add(_ y: inout [Scalar], _ factor: Scalar, _ x: [Scalar]) {
        precondition(x.count == y.count, "vectors of one length")
        if factor == 0 { return }
        y.withUnsafeMutableBufferPointer { y in
            x.withUnsafeBufferPointer { x in
                var index = 0
                while index < y.count {
                    unsafe y[index] += factor * x[index]
                    index += 1
                }
            }
        }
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
    static func products(_ basis: [Scalar], columns: Int, _ q: [Scalar]) -> [Scalar] {
        let n = q.count
        var result = [Scalar](repeating: 0, count: columns)
        basis.withUnsafeBufferPointer { v in
            q.withUnsafeBufferPointer { q in
                var column = 0
                while column + 4 <= columns {
                    let a = column * n
                    let b = a + n
                    let c = b + n
                    let d = c + n
                    var sa: Scalar = 0
                    var sb: Scalar = 0
                    var sc: Scalar = 0
                    var sd: Scalar = 0
                    var row = 0
                    while row < n {
                        let x = unsafe q[row]
                        unsafe sa += v[a + row] * x
                        unsafe sb += v[b + row] * x
                        unsafe sc += v[c + row] * x
                        unsafe sd += v[d + row] * x
                        row += 1
                    }
                    result[column] = sa
                    result[column + 1] = sb
                    result[column + 2] = sc
                    result[column + 3] = sd
                    column += 4
                }
                while column < columns {
                    result[column] = unsafe dot(v, from: column * n, q, count: n)
                    column += 1
                }
            }
        }
        return result
    }

    @inlinable
    static func accumulate(_ w: inout [Scalar], _ basis: [Scalar], _ c: [Scalar]) {
        let n = w.count
        let columns = c.count
        basis.withUnsafeBufferPointer { v in
            w.withUnsafeMutableBufferPointer { w in
                var column = 0
                while column + 4 <= columns {
                    let a = column * n
                    let b = a + n
                    let c2 = b + n
                    let d = c2 + n
                    let ca = c[column]
                    let cb = c[column + 1]
                    let cc = c[column + 2]
                    let cd = c[column + 3]
                    var row = 0
                    while row < n {
                        unsafe w[row] += ca * v[a + row] + cb * v[b + row] + cc * v[c2 + row] + cd * v[d + row]
                        row += 1
                    }
                    column += 4
                }
                while column < columns {
                    let a = column * n
                    let ca = c[column]
                    var row = 0
                    while row < n {
                        unsafe w[row] += ca * v[a + row]
                        row += 1
                    }
                    column += 1
                }
            }
        }
    }
}
