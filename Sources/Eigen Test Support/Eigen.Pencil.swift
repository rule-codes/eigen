public import Eigen
import Sparse_Test_Support

extension Eigen.Pencil {
    public static func string(points: Cardinal, ends: Ends = .fixed) throws(Eigen.Error) -> Self {
        let fixed = ends == .fixed
        let points = Int(bitPattern: points)
        let h = fixed ? 1 / Scalar(points + 1) : 1 / Scalar(points - 1)
        var stiffness: [Sparse.Symmetric<Scalar>.Entry] = []
        var mass: [Sparse.Symmetric<Scalar>.Entry] = []
        let elements = fixed ? points + 1 : points - 1
        var element = 0
        while element < elements {
            let i = fixed ? element - 1 : element
            let j = i + 1
            if i >= 0 {
                stiffness.append(.init(Ordinal(UInt(i)), Ordinal(UInt(i)), 1 / h))
                mass.append(.init(Ordinal(UInt(i)), Ordinal(UInt(i)), 2 * h / 6))
            }
            if j < points {
                stiffness.append(.init(Ordinal(UInt(j)), Ordinal(UInt(j)), 1 / h))
                mass.append(.init(Ordinal(UInt(j)), Ordinal(UInt(j)), 2 * h / 6))
            }
            if i >= 0 && j < points {
                stiffness.append(.init(Ordinal(UInt(i)), Ordinal(UInt(j)), -1 / h))
                mass.append(.init(Ordinal(UInt(i)), Ordinal(UInt(j)), h / 6))
            }
            element += 1
        }
        let a: Sparse.Symmetric<Scalar>
        let b: Sparse.Symmetric<Scalar>
        do throws(Sparse.Error) {
            a = try Sparse.Symmetric(order: Cardinal(UInt(points)), entries: stiffness)
            b = try Sparse.Symmetric(order: Cardinal(UInt(points)), entries: mass)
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
            b = try .tridiagonal(order: Cardinal(UInt(biharmonic.order)), diagonal: 1, subdiagonal: 0)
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
            let ax = try a.applied(to: pair.vector)
            let bx = try b.applied(to: pair.vector)
            var residual: Scalar = 0
            var length: Scalar = 0
            ax.indices.forEach { row in
                let r = ax[row] - pair.value * bx[row]
                residual += r * r
                length += pair.vector[row] * pair.vector[row]
            }
            worst = Swift.max(worst, residual.squareRoot() / ((normA + Swift.abs(pair.value) * normB) * length.squareRoot()))
        }
        return worst
    }

    @inlinable
    public func orthogonality(of pairs: [Eigen.Pair<Scalar>]) throws(Sparse.Error) -> Scalar {
        let products = try pairs.map { pair throws(Sparse.Error) in try b.applied(to: pair.vector) }
        var worst: Scalar = 0
        pairs.indices.forEach { i in
            for j in i..<pairs.count {
                var sum: Scalar = 0
                products[j].indices.forEach { row in sum += pairs[i].vector[row] * products[j][row] }
                worst = Swift.max(worst, Swift.abs(sum - (i == j ? 1 : 0)))
            }
        }
        return worst
    }
}
