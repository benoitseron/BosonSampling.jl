@testset "circuits and loss" begin

### 2d HOM without loss but with ModeList example ###

n = 2
m = 2
i = Input{Bosonic}(first_modes(n,m))
o = FockDetection(ModeOccupation([1,1])) # detecting bunching, should be 0.5 in probability if there was no loss
transmission_amplitude_loss_array = 0:0.1:1
output_proba = []

circuit = LosslessCircuit(2)
interf = BeamSplitter(1/sqrt(2))
target_modes = ModeList([1,2], m)

add_element!(circuit, interf, target_modes)

ev = Event(i,o, circuit)
compute_probability!(ev)

@test isapprox(ev.proba_params.probability, 0., atol = eps())


### 1d with loss example ###

n = 1
m = 1

function lossy_line_example(η_loss)

    circuit = LossyCircuit(1)
    interf = LossyLine(η_loss)
    target_modes = ModeList([1], m)

    add_element_lossy!(circuit, interf, target_modes)
    circuit

end

lossy_line_example(0.9)

transmission_amplitude_loss_array = 0:0.1:1
output_proba = []

i = Input{Bosonic}(to_lossy(first_modes(n,m)))
o = FockDetection(to_lossy(first_modes(n,m)))

for transmission in transmission_amplitude_loss_array

    ev = Event(i,o, lossy_line_example(transmission))
    compute_probability!(ev)
    push!(output_proba, ev.proba_params.probability)
end

@test output_proba ≈ [0.0, 0.010000000000000002, 0.04000000000000001, 0.09, 0.16000000000000003, 0.25, 0.36, 0.48999999999999994, 0.6400000000000001, 0.81, 1.0]

### 2d HOM with loss example ###

n = 2
m = 2
i = Input{Bosonic}(first_modes(n,m))
o = FockDetection(ModeOccupation([2,0])) # detecting bunching, should be 0.5 in probability if there was no loss
transmission_amplitude_loss_array = 0:0.1:1
output_proba = []

function lossy_bs_example(η_loss)

    circuit = LossyCircuit(2)
    interf = LossyBeamSplitter(1/sqrt(2), η_loss)
    target_modes = ModeList([1,2],m)

    add_element_lossy!(circuit, interf, target_modes)
    circuit

end

for transmission in transmission_amplitude_loss_array

    ev = Event(i,o, lossy_bs_example(transmission))
    compute_probability!(ev)
    push!(output_proba, ev.proba_params.probability)
end

@test output_proba ≈ [0.0, 5.0000000000000016e-5, 0.0008000000000000003, 0.004049999999999998, 0.012800000000000004, 0.031249999999999993, 0.06479999999999997, 0.12004999999999996, 0.20480000000000007, 0.32805, 0.4999999999999999]

### building the loop ###

n = 3
m = n
η = 1/sqrt(2) .* ones(m-1)
# 1/sqrt(2) .* [1,0] #ones(m-1) # see selection of target_modes = [i, i+1] for m-1
# [1/sqrt(2), 1] #1/sqrt(2) .* ones(m-1) # see selection of target_modes = [i, i+1] for m-1

# η_loss = 1. .* ones(m-1)

circuit = LosslessCircuit(m) #LossyCircuit(m)

for mode in 1:m-1

    interf = BeamSplitter(η[mode]) #LossyBeamSplitter(reflectivities[mode], η_loss[mode])
    target_modes_in = ModeList([mode, mode+1], m)
    target_modes_out = target_modes_in
    add_element!(circuit, interf, target_modes_in, target_modes_out)

end



i = Input{Bosonic}(first_modes(n,m))

#outputs compatible with two photons top mode
o1 = FockDetection(ModeOccupation([2,1,0]))
o2 = FockDetection(ModeOccupation([2,0,1]))

o_array = [o1,o2]

p_two_photon_first_mode = 0

for o in o_array
    ev = Event(i,o, circuit)
    compute_probability!(ev)
    p_two_photon_first_mode += ev.proba_params.probability
end

@test p_two_photon_first_mode ≈ 0.5

o3 = FockDetection(ModeOccupation([3,0,0]))
ev = Event(i,o3, circuit)
compute_probability!(ev)

@test ev.proba_params.probability ≈ 0.

### equivalence of lossy constructed circuit and nonlossy ###

begin
    n = 3
    m = n

    i = Input{Bosonic}(first_modes(n,m))

    η = 1/sqrt(2) .* ones(m-1)
    # 1/sqrt(2) .* [1,0] #ones(m-1) # see selection of target_modes = [i, i+1] for m-1
    # [1/sqrt(2), 1] #1/sqrt(2) .* ones(m-1) # see selection of target_modes = [i, i+1] for m-1

    η_loss = 1 .* ones(m-1)

    circuit = LossyCircuit(m)

    for mode in 1:m-1


        interf = LossyBeamSplitter(η[mode], η_loss[mode])
        target_modes_in = ModeList([mode, mode+1], circuit.m_real)
        target_modes_out = target_modes_in
        add_element_lossy!(circuit, interf, target_modes_in, target_modes_out)

    end

    sub_circuit_lossy = circuit.U[1:3, 1:3]

    circuit = LosslessCircuit(m)

    for mode in 1:m-1

        interf = BeamSplitter(η[mode])#LossyBeamSplitter(η[mode], η_loss[mode])
        #target_modes_in = ModeList([mode, mode+1], circuit.m_real)
        #target_modes_out = ModeList([mode, mode+1], circuit.m_real)

        target_modes_in = ModeList([mode, mode+1], m)
        target_modes_out = target_modes_in
        add_element!(circuit, interf, target_modes_in, target_modes_out)

    end


    pretty_table(sub_circuit_lossy)
    pretty_table(circuit.U)

    @test sub_circuit_lossy ≈ circuit.U
end


### loop with loss and types ###

begin
    n = 3
    m = n

    i = Input{Bosonic}(first_modes(n,m))

    η = 1/sqrt(2) .* ones(m-1)
    η_loss_bs = 0.9 .* ones(m-1)
    η_loss_lines = 0.9 .* ones(m)
    d = Uniform(0, 2pi)
    ϕ = rand(d, m)

end

circuit = LossyLoop(m, η, η_loss_bs, η_loss_lines, ϕ).circuit

o1 = FockDetection(ModeOccupation([2,1,0]))
o2 = FockDetection(ModeOccupation([2,0,1]))

o_array = [o1,o2]

p_two_photon_first_mode = 0

for o in o_array
    ev = Event(i,o, circuit)
    @show compute_probability!(ev)
    p_two_photon_first_mode += ev.proba_params.probability
end

# The phases ϕ are random, so the probability above has no fixed reference value
# (0.0932 came from one unrecorded draw). Check instead what holds for every ϕ:
# with all losses set to 1 the lossy loop is the lossless loop, whose probabilities
# sum to 1; with loss, the probabilities of detecting all n photons sum to less than 1.
@test 0 < p_two_photon_first_mode < 1

let outs = [collect(e) for e in Combinatorics.multiexponents(m, n)]
    prob(c, o) = (ev = Event(i, FockDetection(ModeOccupation(o)), c);
                  compute_probability!(ev); ev.proba_params.probability)
    lossless = build_loop(m, η, nothing, nothing, nothing, ϕ)
    no_loss = LossyLoop(m, η, ones(m-1), ones(m), ϕ).circuit
    p_lossless = [prob(lossless, o) for o in outs]
    @test sum(p_lossless) ≈ 1
    @test [prob(no_loss, o) for o in outs] ≈ p_lossless atol = 1e-12
    @test 0 < sum(prob(circuit, o) for o in outs) < 1
end

o3 = FockDetection(ModeOccupation([3,0,0]))
ev = Event(i,o3, circuit)
compute_probability!(ev)

@test ev.proba_params.probability ≈ 0.

end

@testset "circuit elements compose in the order they are added" begin
    Random.seed!(9)
    # an element on all modes acts after the earlier ones, like a smaller element
    A, B = RandHaar(3), RandHaar(3)
    c = LosslessCircuit(3)
    add_element!(circuit = c, interf = A, target_modes = [1, 2, 3])
    add_element!(circuit = c, interf = PhaseShift(0.3), target_modes = [2])
    add_element!(circuit = c, interf = B, target_modes = [1, 2, 3])
    @test c.U ≈ A.U * Diagonal([1, exp(0.3im), 1]) * B.U
    # Mach-Zehnder: a photon entering mode 1 leaves in mode 1 with probability sin²(ϕ/2)
    for ϕ in (0.0, π / 3, π / 2, π)
        mz = LosslessCircuit(2)
        add_element!(circuit = mz, interf = BeamSplitter(1 / sqrt(2)), target_modes = [1, 2])
        add_element!(circuit = mz, interf = PhaseShift(ϕ), target_modes = [1])
        add_element!(circuit = mz, interf = BeamSplitter(1 / sqrt(2)), target_modes = [1, 2])
        ev = Event(Input{Bosonic}(first_modes(1, 2)), FockDetection(ModeOccupation([1, 0])), mz)
        @test compute_probability!(ev) ≈ sin(ϕ / 2)^2 atol = 1e-12
    end
end

@testset "each loss element has its own environment modes" begin
    Random.seed!(10)
    one_photon = Input{Bosonic}(first_modes(1, 1))
    for k in 1:4
        c = LossyCircuit(1)
        for _ in 1:k
            add_element_lossy!(c, LossyLine(0.8), ModeList([1], 1))
        end
        @test c.m == 1 + k
        @test c.environment_modes == fill(1, k)
        ev = Event(one_photon, FockDetection(ModeOccupation([1])), c)
        @test compute_probability!(ev) ≈ 0.64^k atol = 1e-12    # lost photons never return
    end

    # the physical block of a circuit is the product of the physical blocks of its elements
    m = 3
    c = LossyCircuit(m)
    blocks = Matrix{ComplexF64}[]
    function embed(u, modes)
        e = Matrix{ComplexF64}(I, m, m)
        e[modes, modes] = u
        e
    end
    for (interf, modes) in ((LossyBeamSplitter(0.6, 0.9), [1, 2]), (LossyLine(0.7), [2]),
                            (RandHaar(3), [1, 2, 3]), (LossyBeamSplitter(0.8, 0.5), [2, 3]),
                            (LossyLine(0.95), [1]))
        add_element_lossy!(c, interf, ModeList(modes, m))
        k = is_lossy(interf) ? interf.m_real : interf.m
        push!(blocks, embed(interf.U[1:k, 1:k], modes))
    end
    @test c.U * c.U' ≈ I atol = 1e-12
    @test c.U_physical ≈ prod(blocks) atol = 1e-12
    @test c.m == m + 6
    @test c.environment_modes == [1, 2, 2, 2, 3, 1]

    # an element without loss still has its environment modes, which stay empty
    c = LossyCircuit(2)
    add_element_lossy!(c, LossyBeamSplitter(1 / sqrt(2), 1.0), ModeList([1, 2], 2))
    add_element_lossy!(c, LossyLine(1.0), ModeList([1], 2))
    add_element_lossy!(c, PhaseShift(0.4), ModeList([2], 2))
    @test c.m == 5 && c.environment_modes == [1, 2, 1]
    @test c.U[1:2, 1:2] ≈ beam_splitter(1 / sqrt(2)) * Diagonal([1, exp(0.4im)]) atol = 1e-12
    @test c.U[3:5, 3:5] ≈ I atol = 1e-12

    # sampling and partitions see all the environment modes
    c = LossyCircuit(2)
    add_element_lossy!(c, LossyBeamSplitter(1 / sqrt(2), 0.9), ModeList([1, 2], 2))
    add_element_lossy!(c, LossyLine(0.8), ModeList([1], 2))
    ev = Event(Input{Bosonic}(first_modes(2, 2)), FockSample(), c)
    sample!(ev)
    @test length(ev.output_measurement.s.state) == c.m == 5
    @test sum(ev.output_measurement.s.state) == 2
    ev = Event(Input{Bosonic}(first_modes(2, 2)), PartitionCountsAll(Partition([Subset([1, 0]), Subset([0, 1])])), c)
    compute_probability!(ev)
    @test sum(ev.proba_params.probability.proba) ≈ 1 atol = 1e-10
end
