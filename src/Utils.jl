function wrapto2pi(input::Real)
    return rem2pi(input, RoundDown)
end

function wraptopi(input::Real)
    return rem2pi(input, RoundNearest)
end

function R1(theta::Real)
    st, ct = sincos(theta)
    z = zero(ct)
    o = one(ct)
    return @SMatrix [
        o   z   z;
        z  ct  st;
        z -st  ct
    ]
end

function R2(theta::Real)
    st, ct = sincos(theta)
    z = zero(ct)
    o = one(ct)
    return @SMatrix [
        ct  z -st;
         z  o   z;
        st  z  ct
    ]
end

function R3(theta::Real)
    st, ct = sincos(theta)
    z = zero(ct)
    o = one(ct)
    return @SMatrix [
         ct  st  z;
        -st  ct  z;
          z   z  o
    ]
end
