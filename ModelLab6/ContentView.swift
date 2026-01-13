import SwiftUI



enum QueueModel: String, CaseIterable, Identifiable {
    case mmn0        = "M|M|n|0 (отказы)"
    case mm1m        = "M|M|1|m (очередь конечная)"
    case mm1inf      = "M|M|1|∞ (очередь бесконечная)"
    case mmnm        = "M|M|n|m (очередь конечная)"
    case mmninf      = "M|M|n|∞ (очередь бесконечная)"
    case closedMMnm  = "Замкнутая: источники N, M|M|n (одно/много-кан.)"

    var id: String { rawValue }

    var isClosed: Bool { self == .closedMMnm }

    var needsN: Bool {
        switch self {
        case .mm1m, .mm1inf: return false
        default: return true
        }
    }

    var needsM: Bool { self == .mm1m || self == .mmnm }
    var needsNsources: Bool { self == .closedMMnm }

    var description: String {
        switch self {
        case .mmn0:
            return "Система с отказами: если все каналы заняты — заявка уходит."
        case .mm1m:
            return "Один канал, очередь ограничена m местами. Если мест нет — заявка уходит."
        case .mm1inf:
            return "Один канал, очередь бесконечная. Требуется стационарность ρ<1."
        case .mmnm:
            return "n каналов, очередь ограничена m местами. Если мест нет — заявка уходит."
        case .mmninf:
            return "n каналов, очередь бесконечная. Требуется стационарность γ=ρ/n<1."
        case .closedMMnm:
            return "Замкнутая СМО: N источников. Каждый свободный источник генерирует заявку с интенсивностью λ; обслуживание экспоненциальное со скоростью μ на канал."
        }
    }
}

enum InputMode: String, CaseIterable, Identifiable {
    case rates = "Интенсивности (λ, μ)"
    case means = "Средние времена (Tмежд, Tобсл)"
    var id: String { rawValue }
}

enum QMathError: Error, CustomStringConvertible {
    case invalidInput(String)
    case unstable(String)

    var description: String {
        switch self {
        case .invalidInput(let s): return s
        case .unstable(let s): return s
        }
    }
}

struct QMath {
    static func factorial(_ n: Int) -> Double {
        if n <= 1 { return 1.0 }
        return (2...n).reduce(1.0) { $0 * Double($1) }
    }

    static func sumPowOverFact(x: Double, n: Int) -> Double {
        guard n >= 0 else { return 0 }
        var term = 1.0
        var sum = 1.0
        if n == 0 { return sum }
        for k in 1...n {
            term *= x / Double(k)
            sum += term
        }
        return sum
    }

    static func sumGeom(m: Int, g: Double) -> Double {
        guard m >= 0 else { return 0 }
        if abs(g - 1.0) < 1e-10 { return Double(m + 1) }
        return (1.0 - pow(g, Double(m + 1))) / (1.0 - g)
    }

    static func sum_r_g_pow(rMax m: Int, g: Double) -> Double {
        guard m >= 1 else { return 0 }
        if abs(g - 1.0) < 1e-8 { return Double(m * (m + 1)) / 2.0 }
        var sum = 0.0
        var gp = g
        for r in 1...m {
            sum += Double(r) * gp
            gp *= g
        }
        return sum
    }
}

struct QueueResults {
    var p0: Double? = nil
    var pReject: Double? = nil
    var qRelative: Double? = nil
    var A: Double? = nil

    var busyServers: Double? = nil
    var Lq: Double? = nil
    var L: Double? = nil
    var Wq: Double? = nil
    var W: Double? = nil

    var passiveSourcesAvg: Double? = nil
    var notes: [String] = []
}

struct QueueSolver {
    static func solve(model: QueueModel,
                      lambda: Double,
                      mu: Double,
                      n: Int,
                      m: Int,
                      sourcesN: Int) throws -> QueueResults
    {
        if lambda <= 0 || mu <= 0 { throw QMathError.invalidInput("λ и μ должны быть > 0.") }
        if model.needsN && n <= 0 { throw QMathError.invalidInput("n должно быть >= 1.") }
        if model.needsM && m < 0 { throw QMathError.invalidInput("m должно быть >= 0.") }
        if model.needsNsources && sourcesN <= 0 { throw QMathError.invalidInput("N (число источников) должно быть >= 1.") }

        if model.isClosed {
            return try solveClosed(lambdaPerSource: lambda, mu: mu, n: n, sourcesN: sourcesN)
        } else {
            return try solveOpen(model: model, lambda: lambda, mu: mu, n: n, m: m)
        }
    }

    private static func solveOpen(model: QueueModel, lambda: Double, mu: Double, n: Int, m: Int) throws -> QueueResults {
        let rho = lambda / mu
        var res = QueueResults()
        res.notes.append("ρ = λ/μ = \(fmt(rho))")

        switch model {
        case .mmn0:
            let denom = QMath.sumPowOverFact(x: rho, n: n)
            let p0 = 1.0 / denom
            let pReject = pow(rho, Double(n)) / QMath.factorial(n) * p0
            let q = 1.0 - pReject
            let A = lambda * q
            let busy = A / mu

            res.p0 = p0
            res.pReject = pReject
            res.qRelative = q
            res.A = A
            res.busyServers = busy

        case .mm1m:
            let K = m + 1
            let p0: Double
            if abs(rho - 1.0) < 1e-10 {
                p0 = 1.0 / Double(K + 1)
            } else {
                p0 = (1.0 - rho) / (1.0 - pow(rho, Double(K + 1)))
            }
            let pReject = pow(rho, Double(K)) * p0
            let q = 1.0 - pReject
            let A = lambda * q

            var Lq = 0.0
            if K >= 2 {
                for k in 2...K {
                    let pk = pow(rho, Double(k)) * p0
                    Lq += Double(k - 1) * pk
                }
            }

            let busy = 1.0 - p0
            let L = Lq + busy

            let Wq = Lq / lambda
            let W = (A > 0) ? (L / A) : nil

            res.p0 = p0
            res.pReject = pReject
            res.qRelative = q
            res.A = A
            res.busyServers = busy
            res.Lq = Lq
            res.L = L
            res.Wq = Wq
            res.W = W

        case .mm1inf:
            if rho >= 1.0 {
                throw QMathError.unstable("Для M|M|1|∞ нужен стационарный режим: ρ=λ/μ < 1. Сейчас ρ=\(fmt(rho)).")
            }
            let Lq = (rho * rho) / (1.0 - rho)
            let L = rho / (1.0 - rho)
            let Wq = Lq / lambda
            let W = L / lambda

            res.p0 = 1.0 - rho
            res.pReject = 0.0
            res.qRelative = 1.0
            res.A = lambda
            res.busyServers = rho
            res.Lq = Lq
            res.L = L
            res.Wq = Wq
            res.W = W

        case .mmnm:
            let gamma = rho / Double(n)
            res.notes.append("γ = ρ/n = \(fmt(gamma))")

            let sum0n = QMath.sumPowOverFact(x: rho, n: n)
            let coef = pow(rho, Double(n)) / QMath.factorial(n)
            let sumGeomR = QMath.sumGeom(m: m, g: gamma) - 1.0

            let denom = sum0n + coef * sumGeomR
            let p0 = 1.0 / denom

            let pReject = coef * pow(gamma, Double(m)) * p0
            let q = 1.0 - pReject
            let A = lambda * q
            let busy = A / mu

            let Lq = coef * p0 * QMath.sum_r_g_pow(rMax: m, g: gamma)
            let L = Lq + busy

            let Wq = Lq / lambda
            let W = (A > 0) ? (L / A) : nil

            res.p0 = p0
            res.pReject = pReject
            res.qRelative = q
            res.A = A
            res.busyServers = busy
            res.Lq = Lq
            res.L = L
            res.Wq = Wq
            res.W = W

        case .mmninf:
            let gamma = rho / Double(n)
            res.notes.append("γ = ρ/n = \(fmt(gamma))")

            if gamma >= 1.0 {
                throw QMathError.unstable("Для M|M|n|∞ нужен стационарный режим: γ=ρ/n < 1. Сейчас γ=\(fmt(gamma)).")
            }

            let sum0n_1 = QMath.sumPowOverFact(x: rho, n: max(n - 1, 0))
            let termN = pow(rho, Double(n)) / (QMath.factorial(n) * (1.0 - gamma))
            let p0 = 1.0 / (sum0n_1 + termN)

            let coef = pow(rho, Double(n)) / QMath.factorial(n)
            let Lq = p0 * coef * (gamma / pow(1.0 - gamma, 2.0))
            let busy = rho
            let L = Lq + busy

            let Wq = Lq / lambda
            let W = L / lambda

            res.p0 = p0
            res.pReject = 0.0
            res.qRelative = 1.0
            res.A = lambda
            res.busyServers = busy
            res.Lq = Lq
            res.L = L
            res.Wq = Wq
            res.W = W

        case .closedMMnm:
            break
        }

        return res
    }

    private static func solveClosed(lambdaPerSource: Double, mu: Double, n: Int, sourcesN N: Int) throws -> QueueResults {
        var res = QueueResults()
        res.notes.append("Замкнутая: N=\(N), n=\(n)")
        res.notes.append("λ(на источник) = \(fmt(lambdaPerSource)), μ(на канал) = \(fmt(mu))")

        var p: [Double] = Array(repeating: 0.0, count: N + 1)
        p[0] = 1.0

        for k in 1...N {
            let lambdaPrev = Double(N - (k - 1)) * lambdaPerSource
            let muK = Double(min(k, n)) * mu
            if muK <= 0 { throw QMathError.invalidInput("μ_k=0 — проверь n и μ.") }
            p[k] = p[k - 1] * (lambdaPrev / muK)
        }

        let sumP = p.reduce(0.0, +)
        if sumP <= 0 { throw QMathError.unstable("Не удалось нормировать вероятности (sumP<=0).") }
        for k in 0...N { p[k] /= sumP }

        let p0 = p[0]
        var L = 0.0
        var busy = 0.0
        var Lq = 0.0
        var throughput = 0.0

        for k in 0...N {
            let pk = p[k]
            L += Double(k) * pk
            let inService = Double(min(k, n))
            busy += inService * pk
            let qk = max(0, k - n)
            Lq += Double(qk) * pk
            let muK = Double(min(k, n)) * mu
            throughput += muK * pk
        }

        let W = (throughput > 0) ? (L / throughput) : nil
        let Wq = (throughput > 0) ? (Lq / throughput) : nil

        res.p0 = p0
        res.A = throughput
        res.busyServers = busy
        res.L = L
        res.Lq = Lq
        res.W = W
        res.Wq = Wq
        res.passiveSourcesAvg = L

        return res
    }

    static func fmt(_ x: Double) -> String { String(format: "%.6f", x) }
}

struct MainCalculatorView: View {
    @State private var model: QueueModel = .mmnm
    @State private var inputMode: InputMode = .rates

    @State private var lambdaText: String = "7"
    @State private var muText: String = "4"
    @State private var tArrText: String = "0.142857"
    @State private var tServText: String = "0.25"

    @State private var nText: String = "2"
    @State private var mText: String = "5"
    @State private var sourcesNText: String = "10"

    @State private var result: QueueResults? = nil
    @State private var errorText: String? = nil

    var body: some View {
        VStack(alignment: .leading, spacing: 14) {
            Text("Определение характеристик марковских СМО")
                .font(.title2).bold()

            VStack(alignment: .leading, spacing: 10) {
                Picker("Модель", selection: $model) {
                    ForEach(QueueModel.allCases) { item in
                        Text(item.rawValue).tag(item)
                    }
                }
                .pickerStyle(.menu)

                Text(model.description)
                    .foregroundStyle(.secondary)
                    .fixedSize(horizontal: false, vertical: true)

                Picker("Режим ввода", selection: $inputMode) {
                    ForEach(InputMode.allCases) { mode in
                        Text(mode.rawValue).tag(mode)
                    }
                }
                .pickerStyle(.segmented)
            }

            GroupBox("Параметры") {
                VStack(alignment: .leading, spacing: 10) {
                    if inputMode == .rates {
                        HStack {
                            labeledField(model.isClosed ? "λ (на 1 источник, 1/час)" : "λ (заявок/час)", text: $lambdaText)
                            labeledField("μ (обслуж./час на канал)", text: $muText)
                        }
                    } else {
                        HStack {
                            labeledField(model.isClosed ? "Tмежд (на 1 источник, час)" : "Tмежд (час)", text: $tArrText)
                            labeledField("Tобсл (час)", text: $tServText)
                        }
                        Text("Подсказка: λ = 1/Tмежд, μ = 1/Tобсл")
                            .font(.caption)
                            .foregroundStyle(.secondary)
                    }

                    HStack {
                        labeledField("n (каналов)", text: $nText)
                            .disabled(!model.needsN)
                            .opacity(model.needsN ? 1 : 0.45)

                        labeledField("m (мест в очереди)", text: $mText)
                            .disabled(!model.needsM)
                            .opacity(model.needsM ? 1 : 0.45)

                        labeledField("N (источников, замкн.)", text: $sourcesNText)
                            .disabled(!model.needsNsources)
                            .opacity(model.needsNsources ? 1 : 0.45)
                    }

                    HStack(spacing: 10) {
                        Button("Рассчитать") { compute() }
                            .keyboardShortcut(.defaultAction)

                        Button("Сброс") {
                            result = nil
                            errorText = nil
                        }
                    }
                }
                .padding(.vertical, 4)
            }

            if let errorText {
                Text(errorText)
                    .foregroundStyle(.red)
                    .textSelection(.enabled)
            }

            if let result {
                resultsView(result)
            } else {
                Text("Введите параметры и нажмите «Рассчитать».")
                    .foregroundStyle(.secondary)
            }

            Spacer()
        }
        .frame(minWidth: 1040, minHeight: 680)
        .padding(16)
    }

    @ViewBuilder
    private func resultsView(_ r: QueueResults) -> some View {
        GroupBox("Результаты") {
            VStack(alignment: .leading, spacing: 8) {
               

                row("P0 (система пуста)", r.p0)
                row("pотк (уход/отказ)", r.pReject)
                row("q (отн. пропускная)", r.qRelative)
                row("A (обслужено/час)", r.A)

                Divider()

                row("k (ср. занятых каналов)", r.busyServers)
                row("Lq (ср. очередь)", r.Lq)
                row("L (ср. в системе)", r.L)
                row("Wq (ожидание, час)", r.Wq)
                row("W (в системе, час)", r.W)

                if model.isClosed {
                    row("Среднее число источников, требующих обслуживания", r.passiveSourcesAvg)
                }

              
            }
            .padding(.vertical, 4)
        }
    }

    private func row(_ label: String, _ value: Double?) -> some View {
        HStack {
            Text(label)
            Spacer()
            Text(value.map { String(format: "%.6f", $0) } ?? "—")
                .font(.system(.body, design: .monospaced))
        }
    }

    private func labeledField(_ label: String, text: Binding<String>) -> some View {
        VStack(alignment: .leading, spacing: 4) {
            Text(label).font(.caption).foregroundStyle(.secondary)
            TextField("", text: text)
                .textFieldStyle(.roundedBorder)
                .frame(maxWidth: .infinity)
        }
    }

    private func compute() {
        errorText = nil
        result = nil

        do {
            let n = try parseInt(nText, name: "n")
            let m = try parseInt(mText, name: "m")
            let sourcesN = try parseInt(sourcesNText, name: "N")

            let lambda: Double
            let mu: Double

            if inputMode == .rates {
                lambda = try parseDouble(lambdaText, name: "λ")
                mu = try parseDouble(muText, name: "μ")
            } else {
                let tArr = try parseDouble(tArrText, name: "Tмежд")
                let tServ = try parseDouble(tServText, name: "Tобсл")
                if tArr <= 0 || tServ <= 0 { throw QMathError.invalidInput("Средние времена должны быть > 0.") }
                lambda = 1.0 / tArr
                mu = 1.0 / tServ
            }

            let nn = model.needsN ? n : 1
            let mm = model.needsM ? m : 0
            let Nsrc = model.needsNsources ? sourcesN : 0

            result = try QueueSolver.solve(model: model, lambda: lambda, mu: mu, n: nn, m: mm, sourcesN: Nsrc)
        } catch let e as QMathError {
            errorText = "Ошибка: \(e.description)"
        } catch {
            errorText = "Ошибка: \(error.localizedDescription)"
        }
    }

    private func parseDouble(_ s: String, name: String) throws -> Double {
        let t = s.replacingOccurrences(of: ",", with: ".").trimmingCharacters(in: .whitespacesAndNewlines)
        guard let v = Double(t) else { throw QMathError.invalidInput("Неверное число для \(name).") }
        return v
    }

    private func parseInt(_ s: String, name: String) throws -> Int {
        let t = s.trimmingCharacters(in: .whitespacesAndNewlines)
        guard let v = Int(t) else { throw QMathError.invalidInput("Неверное целое число для \(name).") }
        return v
    }
}
