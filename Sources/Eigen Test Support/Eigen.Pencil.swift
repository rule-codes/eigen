public import Eigen
import Sparse_Test_Support

extension Eigen.Pencil {
    public static func string(points: Cardinal, ends: Ends = .fixed) throws(Eigen.Error) -> Self {
        let one: Scalar = 1
        let inner = Scalar(UInt(points))
        let h = one / (ends == .fixed ? inner + one : inner - one)
        var stiffness: [Sparse.Symmetric<Scalar>.Entry] = []
        var mass: [Sparse.Symmetric<Scalar>.Entry] = []
        var before: Ordinal? = nil
        for point in 0..<UInt(points) {
            let here = Ordinal(point)
            if ends == .fixed || before != nil {
                stiffness.append(.init(here, here, one / h))
                mass.append(.init(here, here, h / 3))
            }
            if let before {
                stiffness.append(.init(before, here, -one / h))
                mass.append(.init(before, here, h / 6))
                stiffness.append(.init(before, before, one / h))
                mass.append(.init(before, before, h / 3))
            }
            before = here
        }
        if let before, ends == .fixed {
            stiffness.append(.init(before, before, one / h))
            mass.append(.init(before, before, h / 3))
        }
        let a: Sparse.Symmetric<Scalar>
        let b: Sparse.Symmetric<Scalar>
        do throws(Sparse.Error) {
            a = try Sparse.Symmetric(order: points, entries: stiffness)
            b = try Sparse.Symmetric(order: points, entries: mass)
        } catch {
            throw .order
        }
        return try Self(a, b)
    }

    public static func plate(rows: Cardinal, columns: Cardinal, spacing h: Scalar) throws(Eigen.Error) -> Self {
        let a: Sparse.Symmetric<Scalar>
        let b: Sparse.Symmetric<Scalar>
        do throws(Sparse.Error) {
            let biharmonic = try Sparse.Symmetric<Scalar>.biharmonic(rows: rows, columns: columns)
            a = biharmonic.scaled(by: 1 / (h * h * h * h))
            b = try .tridiagonal(order: Cardinal(UInt(a.diagonal.count)), diagonal: 1, subdiagonal: 0)
        } catch {
            throw .order
        }
        return try Self(a, b)
    }

    @inlinable
    public func residual(of pairs: [Eigen.Pair<Scalar>]) throws(Sparse.Error) -> Scalar {
        let normA = a.norm
        let normB = b.norm
        var worst: Scalar = 0
        for pair in pairs {
            var residual: Scalar = 0
            for (ax, bx) in try zip(a.applied(to: pair.vector), b.applied(to: pair.vector)) {
                let r = ax - pair.value * bx
                residual += r * r
            }
            let length = pair.vector.reduce(0) { $0 + $1 * $1 }
            worst = Swift.max(worst, residual.squareRoot() / ((normA + pair.value.magnitude * normB) * length.squareRoot()))
        }
        return worst
    }

    @inlinable
    public func orthogonality(of pairs: [Eigen.Pair<Scalar>]) throws(Sparse.Error) -> Scalar {
        var worst: Scalar = 0
        for (i, left) in pairs.enumerated() {
            let product = try b.applied(to: left.vector)
            for (j, right) in pairs.enumerated() where j <= i {
                let sum = zip(right.vector, product).reduce(0) { $0 + $1.0 * $1.1 }
                let expected: Scalar = i == j ? 1 : 0
                worst = Swift.max(worst, (sum - expected).magnitude)
            }
        }
        return worst
    }
}
