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
        Self.columns(diagonal: diagonal, subdiagonal: subdiagonal, vectors: false).map({ $0.value })
    }

    @inlinable
    public var pairs: [Eigen.Pair<Scalar>] {
        Self.columns(diagonal: diagonal, subdiagonal: subdiagonal, vectors: true)
            .map { Eigen.Pair(value: $0.value, vector: $0.vector) }
    }

    @inlinable
    internal static func columns(diagonal: [Scalar], subdiagonal: [Scalar], vectors: Bool) -> [Column] {
        var columns: [Column] = []
        columns.reserveCapacity(diagonal.count)
        for (index, value) in diagonal.enumerated() {
            columns.append(
                Column(
                    value: value,
                    coupling: index < subdiagonal.count ? subdiagonal[index] : 0,
                    last: index == diagonal.indices.last ? 1 : 0,
                    vector: vectors ? diagonal.indices.map { $0 == index ? 1 : 0 } : []
                )
            )
        }
        columns.withUnsafeMutableBufferPointer { columns in
            var l = 0
            while l < columns.count {
                var iterations = 0
                while true {
                    var m = l
                    while m + 1 < columns.count {
                        let size = unsafe columns[m].value.magnitude + columns[m + 1].value.magnitude
                        if unsafe columns[m].coupling.magnitude <= Scalar.ulpOfOne * size { break }
                        m += 1
                    }
                    if m == l || iterations == 60 { break }
                    iterations += 1
                    unsafe sweep(columns, from: l, through: m)
                }
                l += 1
            }
        }
        columns.sort { $0.value < $1.value }
        return columns
    }

    @inlinable
    internal static func sweep(_ columns: UnsafeMutableBufferPointer<Column>, from l: Int, through m: Int) {
        let e = unsafe columns[l].coupling
        let ratio = unsafe (columns[l + 1].value - columns[l].value) / (e + e)
        let root = hypotenuse(ratio, 1)
        var g = unsafe columns[m].value - columns[l].value + e / (ratio + (ratio >= 0 ? root : -root))
        var s: Scalar = 1
        var c: Scalar = 1
        var p: Scalar = 0
        var high = m
        while high > l, high > 0, high < columns.count {
            let f = unsafe s * columns[high - 1].coupling
            let b = unsafe c * columns[high - 1].coupling
            let length = hypotenuse(f, g)
            unsafe columns[high].coupling = length
            if length == 0 {
                unsafe columns[high].value -= p
                unsafe columns[m].coupling = 0
                return
            }
            s = f / length
            c = g / length
            g = unsafe columns[high].value - p
            let r = unsafe (columns[high - 1].value - g) * s + (c * b + c * b)
            p = s * r
            unsafe columns[high].value = g + p
            g = c * r - b
            unsafe Column.rotate(&columns[high - 1], &columns[high], cosine: c, sine: s)
            high -= 1
        }
        unsafe columns[l].value -= p
        unsafe columns[l].coupling = g
        unsafe columns[m].coupling = 0
    }

    @inlinable
    internal static func hypotenuse(_ a: Scalar, _ b: Scalar) -> Scalar {
        let large = Swift.max(a.magnitude, b.magnitude)
        if large == 0 { return 0 }
        let ratio = Swift.min(a.magnitude, b.magnitude) / large
        let one: Scalar = 1
        return large * (one + ratio * ratio).squareRoot()
    }
}
