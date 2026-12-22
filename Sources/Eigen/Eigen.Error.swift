extension Eigen {
    public enum Error: Swift.Error, Hashable {
        case order
        case count
        case shift
        case incomplete
    }
}
