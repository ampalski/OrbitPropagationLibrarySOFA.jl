function wrapto2pi(input::Float64)
    return rem2pi(input, RoundDown)
end

function wraptopi(input::Float64)
    return rem2pi(input, RoundNearest)
end

function R1(theta::Float64)
    R = zeros(3, 3)
    R[1, 1] = 1.0
    ct = cos(theta)
    st = sin(theta)
    R[2, 2] = ct
    R[3, 3] = ct
    R[2, 3] = st
    R[3, 2] = -st

    return SMatrix{3, 3, Float64}(R)
end

function R2(theta::Float64)
    R = zeros(3, 3)
    R[2, 2] = 1.0
    ct = cos(theta)
    st = sin(theta)
    R[1, 1] = ct
    R[3, 3] = ct
    R[3, 1] = st
    R[1, 3] = -st

    return SMatrix{3, 3, Float64}(R)
end

function R3(theta::Float64)
    R = zeros(3, 3)
    R[3, 3] = 1.0
    ct = cos(theta)
    st = sin(theta)
    R[2, 2] = ct
    R[1, 1] = ct
    R[1, 2] = st
    R[2, 1] = -st

    return SMatrix{3, 3, Float64}(R)
end
