public import Eigen

extension Eigen.Pencil {
    public enum Ends: Hashable, Sendable {
        case fixed
        case free
    }
}
