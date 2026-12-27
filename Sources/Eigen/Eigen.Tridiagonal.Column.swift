extension Eigen.Tridiagonal {
    @usableFromInline
    internal struct Column {
        @usableFromInline var value: Scalar
        @usableFromInline var coupling: Scalar
        @usableFromInline var last: Scalar
        @usableFromInline var vector: [Scalar]

        @inlinable
        init(value: Scalar, coupling: Scalar, last: Scalar, vector: [Scalar]) {
            self.value = value
            self.coupling = coupling
            self.last = last
            self.vector = vector
        }
    }
}

extension Eigen.Tridiagonal.Column {
    @inlinable
    static func rotate(_ low: inout Self, _ high: inout Self, cosine c: Scalar, sine s: Scalar) {
        (low.last, high.last) = (c * low.last - s * high.last, s * low.last + c * high.last)
        var x = low.vector.mutableSpan
        var y = high.vector.mutableSpan
        precondition(x.count == y.count, "vectors of one length")
        var row = 0
        while row < x.count {
            let a = unsafe x[unchecked: row]
            let b = unsafe y[unchecked: row]
            unsafe x[unchecked: row] = c * a - s * b
            unsafe y[unchecked: row] = s * a + c * b
            row += 1
        }
    }
}
