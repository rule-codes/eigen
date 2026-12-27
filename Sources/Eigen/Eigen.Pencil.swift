extension Eigen {
    public struct Pencil<Scalar: BinaryFloatingPoint> {
        public let a: Sparse.Symmetric<Scalar>
        public let b: Sparse.Symmetric<Scalar>

        @inlinable
        public init(_ a: Sparse.Symmetric<Scalar>, _ b: Sparse.Symmetric<Scalar>) throws(Eigen.Error) {
            guard a.order == b.order else { throw .order }
            self.a = a
            self.b = b
        }
    }
}

extension Eigen.Pencil: Equatable {}
extension Eigen.Pencil: Sendable where Scalar: Sendable {}

extension Eigen.Pencil {
    @inlinable
    public func lowest(_ count: Cardinal, options: Options = Options()) throws(Eigen.Error) -> [Eigen.Pair<Scalar>] {
        let count = Int(clamping: count)
        guard count <= a.order else { throw .count }
        guard count > 0 else { return [] }
        var solver = try Eigen.Lanczos(pencil: self, options: options)
        return try solver.lowest(count)
    }
}

extension Eigen.Pencil: Swift.Hashable where Scalar: Swift.Hashable {}
