//
// FoldMC.swift
// Simple 2D lattice HP model Monte-Carlo protein folding simulator (toy).
// HP model: amino acids are hydrophobic (H) or polar (P). Energy favors non-sequential H-H contacts.
// Swift 5+
//

import Foundation

enum Residue { case H, P }
struct Pos: Hashable { let x: Int; let y: Int }

class Chain {
    var seq: [Residue]
    var coords: [Pos] // coords[i] gives position of residue i
    init(seq: [Residue]) {
        self.seq = seq
        // start straight horizontal
        coords = (0..<seq.count).map { Pos(x: $0, y: 0) }
    }
    
    func neighbors(_ p: Pos) -> [Pos] {
        return [Pos(x: p.x+1,y:p.y), Pos(x:p.x-1,y:p.y), Pos(x:p.x,y:p.y+1), Pos(x:p.x,y:p.y-1)]
    }
    
    // compute HP energy: -1 for each non-sequential H-H contact (count each pair once)
    func energy() -> Int {
        var occupied: [Pos:Int] = [:]
        for (i,p) in coords.enumerated() { occupied[p] = i }
        var e = 0
        for i in 0..<seq.count {
            if seq[i] == .H {
                let p = coords[i]
                for n in neighbors(p) {
                    if let j = occupied[n], abs(j - i) > 1 && seq[j] == .H {
                        e -= 1
                    }
                }
            }
        }
        return e/2 // each contact counted twice
    }
    
    // Random pivot move: choose a pivot index (1..n-2) and rotate tail 90deg CW or CCW if valid (no overlaps)
    func pivotMove() -> Bool {
        let n = seq.count
        let pivot = Int.random(in: 1..<(n-1))
        let dir = Bool.random() ? 1 : -1
        let pivotPos = coords[pivot]
        // rotate tail coords[pivot+1...end] around pivot
        var newCoords = coords
        for i in (pivot+1)..<n {
            let relx = coords[i].x - pivotPos.x
            let rely = coords[i].y - pivotPos.y
            // rotation 90deg: (x,y) -> ( -y, x ) for CW; ( y, -x ) for CCW (depends)
            let nx = dir == 1 ? -rely : rely
            let ny = dir == 1 ? relx : -relx
            newCoords[i] = Pos(x: pivotPos.x + nx, y: pivotPos.y + ny)
        }
        // check self-avoiding: no duplicate positions
        var set = Set<Pos>()
        for i in 0..<n {
            let p = i <= pivot ? coords[i] : newCoords[i]
            if set.contains(p) { return false } // invalid move
            set.insert(p)
        }
        // commit
        for i in (pivot+1)..<n { coords[i] = newCoords[i] }
        return true
    }
}

// Metropolis Monte Carlo: attempt pivot moves; accept if energy lower or by Boltzmann probability
func runMonteCarlo(chain: Chain, steps: Int, temp: Double) {
    var bestEnergy = chain.energy()
    var bestCoords = chain.coords
    for s in 0..<steps {
        let oldE = chain.energy()
        let backup = chain.coords
        let moved = chain.pivotMove()
        if !moved {
            continue
        }
        let newE = chain.energy()
        let dE = Double(newE - oldE)
        if dE <= 0 {
            // accept
        } else {
            let prob = exp(-dE / temp)
            if Double.random(in: 0...1) > prob {
                // reject
                chain.coords = backup
            }
        }
        let curE = chain.energy()
        if curE < bestEnergy {
            bestEnergy = curE
            bestCoords = chain.coords
        }
        if s % (steps/10) == 0 {
            print("step \(s) energy \(curE) best \(bestEnergy)")
        }
    }
    chain.coords = bestCoords
    print("Final best energy:", bestEnergy)
}

// simple pretty-print lattice
func printChain(chain: Chain) {
    let coords = chain.coords
    let xs = coords.map { $0.x }; let ys = coords.map { $0.y }
    let minx = xs.min()!, maxx = xs.max()!, miny = ys.min()!, maxy = ys.max()!
    var grid = Dictionary(uniqueKeysWithValues: zip(0..< (maxy-miny+1) , Array(repeating: Array(repeating: " ", count: maxx-minx+1), count: maxy-miny+1)))
    for (i,p) in coords.enumerated() {
        let ch = chain.seq[i] == .H ? "H" : "P"
        let gx = p.x - minx; let gy = maxy - p.y
        grid[gy]?[gx] = ch
    }
    for r in 0..<(maxy-miny+1) {
        var line = ""
        for c in 0..<(maxx-minx+1) {
            line += grid[r]?[c] ?? "."
        }
        print(line)
    }
}

// Demo: run on a small HP sequence
func demoFoldMC() {
    print("=== FoldMC Demo (HP model) ===")
    // create sequence H/P alternating with some H-run
    let seq: [Residue] = Array("HHPHPHHPPHH".map { $0 == "H" ? Residue.H : Residue.P })
    let chain = Chain(seq: seq)
    print("Initial energy:", chain.energy())
    runMonteCarlo(chain: chain, steps: 20000, temp: 1.0)
    print("Final coords and structure:")
    printChain(chain: chain)
}

demoFoldMC()
