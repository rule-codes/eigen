extension Eigen.Pencil {
    public struct Options {
        public var shift: Scalar?
        public var tolerance: Scalar
        public var basis: Cardinal?
        public var seed: UInt64

        @inlinable
        public init(
            shift: Scalar? = nil,
            tolerance: Scalar = Scalar.ulpOfOne.squareRoot() * Scalar.ulpOfOne.squareRoot().squareRoot(),
            basis: Cardinal? = nil,
            seed: UInt64 = 0
        ) {
            self.shift = shift
            self.tolerance = tolerance
            self.basis = basis
            self.seed = seed
        }
    }
}

extension Eigen.Pencil.Options: Equatable {}
extension Eigen.Pencil.Options: Sendable where Scalar: Sendable {}

extension Eigen.Pencil.Options: Swift.Hashable where Scalar: Swift.Hashable {}
