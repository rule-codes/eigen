extension Eigen {
    public enum Error: Swift.Error, Hashable, Sendable {
        case order
        case count
        case shift
        case incomplete
    }
}
