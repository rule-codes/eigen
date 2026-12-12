extension Eigen {
    public struct Tridiagonal<Scalar: BinaryFloatingPoint> {
        public let diagonal: [Scalar]
        public let subdiagonal: [Scalar]

        @inlinable
        public init(diagonal: [Scalar], subdiagonal: [Scalar]) throws(Eigen.Error) {
            guard subdiagonal.count == diagonal.dropFirst().count else { throw .order }
            self.diagonal = diagonal
            self.subdiagonal = subdiagonal
        }
    }
}

extension Eigen.Tridiagonal: Equatable {}
extension Eigen.Tridiagonal: Hashable where Scalar: Hashable {}
extension Eigen.Tridiagonal: Sendable where Scalar: Sendable {}

extension Eigen.Tridiagonal {
    @inlinable
    public var values: [Scalar] {
        Self.decomposed(diagonal: diagonal, subdiagonal: subdiagonal, rows: 0).values
    }

    @inlinable
    public var pairs: [Eigen.Pair<Scalar>] {
        let order = diagonal.count
        let result = Self.decomposed(diagonal: diagonal, subdiagonal: subdiagonal, rows: order)
        return (0..<order).map { index in
            Eigen.Pair(value: result.values[index], vector: Array(result.vectors[(index * order)..<((index + 1) * order)]))
        }
    }

    @inlinable
    internal static func decomposed(
        diagonal: [Scalar],
        subdiagonal: [Scalar],
        rows: Int
    ) -> (values: [Scalar], vectors: [Scalar]) {
        let order = diagonal.count
        if order == 0 { return ([], []) }
        var d = diagonal
        var e: [Scalar] = []
        e.reserveCapacity(order)
        e.append(contentsOf: subdiagonal)
        e.append(0)
        var z = [Scalar](repeating: 0, count: order * rows)
        var row = 0
        while row < rows {
            z[(order - rows + row) * rows + row] = 1
            row += 1
        }
        let epsilon = Scalar.ulpOfOne
        var l = 0
        while l < order {
            var iterations = 0
            while true {
                var m = l
                while m < order - 1 {
                    let size = Swift.abs(d[m]) + Swift.abs(d[m + 1])
                    if Swift.abs(e[m]) <= epsilon * size { break }
                    m += 1
                }
                if m == l || iterations == 60 { break }
                iterations += 1
                var g = (d[l + 1] - d[l]) / (2 * e[l])
                var r = Self.hypotenuse(g, 1)
                g = d[m] - d[l] + e[l] / (g + (g >= 0 ? r : -r))
                var s: Scalar = 1
                var c: Scalar = 1
                var p: Scalar = 0
                var i = m - 1
                var underflow = false
                while i >= l {
                    var f = s * e[i]
                    let b = c * e[i]
                    r = Self.hypotenuse(f, g)
                    e[i + 1] = r
                    if r == 0 {
                        d[i + 1] -= p
                        e[m] = 0
                        underflow = true
                        break
                    }
                    s = f / r
                    c = g / r
                    g = d[i + 1] - p
                    r = (d[i] - g) * s + 2 * c * b
                    p = s * r
                    d[i + 1] = g + p
                    g = c * r - b
                    var row = 0
                    while row < rows {
                        f = z[(i + 1) * rows + row]
                        z[(i + 1) * rows + row] = s * z[i * rows + row] + c * f
                        z[i * rows + row] = c * z[i * rows + row] - s * f
                        row += 1
                    }
                    i -= 1
                }
                if underflow { continue }
                d[l] -= p
                e[l] = g
                e[m] = 0
            }
            l += 1
        }
        var index = 0
        while index < order {
            var least = index
            var other = index + 1
            while other < order {
                if d[other] < d[least] { least = other }
                other += 1
            }
            if least != index {
                d.swapAt(index, least)
                var row = 0
                while row < rows {
                    z.swapAt(index * rows + row, least * rows + row)
                    row += 1
                }
            }
            index += 1
        }
        return (d, z)
    }

    @inlinable
    internal static func hypotenuse(_ a: Scalar, _ b: Scalar) -> Scalar {
        let x = Swift.abs(a)
        let y = Swift.abs(b)
        let large = Swift.max(x, y)
        if large == 0 { return 0 }
        let ratio = Swift.min(x, y) / large
        return large * (1 + ratio * ratio).squareRoot()
    }
}
