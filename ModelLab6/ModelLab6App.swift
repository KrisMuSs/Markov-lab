import SwiftUI

@main
struct MarkovLabApp: App {
    var body: some Scene {
        WindowGroup {
            MainCalculatorView()
        }
        .windowStyle(.titleBar)
    }
}
