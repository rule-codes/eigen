extension Eigen {
    public struct Pair<Scalar> {
        public let value: Scalar
        public let vector: [Scalar]

        @inlinable
        public init(value: Scalar, vector: [Scalar]) {
            self.value = value
            self.vector = vector
        }
    }
}

extension Eigen.Pair: Equatable where Scalar: Equatable {}
extension Eigen.Pair: Hashable where Scalar: Hashable {}
extension Eigen.Pair: Sendable where Scalar: Sendable {}
