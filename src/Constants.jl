# This file uses routines and computations derived from software provided by
# SOFA under license (see the LICENSE); and does not itself constitute software
# provided by and/or endorsed by SOFA.

# add to this from sofam.h as needed
const EOP = load("$(dirname(@__DIR__))/data/EOP.jld2")["EOP"]
const maxEOP = 61216

const WGS84 = 1
const GRS80 = 2
const WGS72 = 3

const R2AS = 206264.8062470963551564734
const AS2R = 4.848136811095359935899141e-6
const S2R = 7.272205216643039903848712e-5 #seconds to radians

const S2Days = 1 / 86000.0

const J00 = 2451545.0
const JM0 = 2400000.5
const JM00 = 51544.5

const TTMTAI = 32.184

const AU = 149597870.7 #km
const CMPS = 299792458.0 #m/s

const drift = [
    37300.0 0.001296;
    37300.0 0.001296;
    37300.0 0.001296;
    37665.0 0.0011232;
    37665.0 0.0011232;
    38761.0 0.001296;
    38761.0 0.001296;
    38761.0 0.001296;
    38761.0 0.001296;
    38761.0 0.001296;
    38761.0 0.001296;
    38761.0 0.001296;
    39126.0 0.002592;
    39126.0 0.002592
]
const changes = [
    36934.0 1.417818;
    37300.0 1.422818;
    37512.0 1.372818;
    37665.0 1.845858;
    38334.0 1.945858;
    38395.0 3.24013;
    38486.0 3.34013;
    38639.0 3.44013;
    38761.0 3.54013;
    38820.0 3.64013;
    38942.0 3.74013;
    39004.0 3.84013;
    39126.0 4.31317;
    39887.0 4.21317;
    41317.0 10.0;
    41499.0 11.0;
    41683.0 12.0;
    42048.0 13.0;
    42413.0 14.0;
    42778.0 15.0;
    43144.0 16.0;
    43509.0 17.0;
    43874.0 18.0;
    44239.0 19.0;
    44786.0 20.0;
    45151.0 21.0;
    45516.0 22.0;
    46247.0 23.0;
    47161.0 24.0;
    47892.0 25.0;
    48257.0 26.0;
    48804.0 27.0;
    49169.0 28.0;
    49534.0 29.0;
    50083.0 30.0;
    50630.0 31.0;
    51179.0 32.0;
    53736.0 33.0;
    54832.0 34.0;
    56109.0 35.0;
    57204.0 36.0;
    57754.0 37.0
]
const nutTerms = [
    0.0 0.0 0.0 0.0 1.0 -171996.0 -174.2 92025.0 8.9;
    0.0 0.0 2.0 -2.0 2.0 -13187.0 -1.6 5736.0 -3.1;
    0.0 0.0 2.0 0.0 2.0 -2274.0 -0.2 977.0 -0.5;
    0.0 0.0 0.0 0.0 2.0 2062.0 0.2 -895.0 0.5;
    0.0 -1.0 0.0 0.0 0.0 -1426.0 3.4 54.0 -0.1;
    1.0 0.0 0.0 0.0 0.0 712.0 0.1 -7.0 0.0;
    0.0 1.0 2.0 -2.0 2.0 -517.0 1.2 224.0 -0.6;
    0.0 0.0 2.0 0.0 1.0 -386.0 -0.4 200.0 0.0;
    1.0 0.0 2.0 0.0 2.0 -301.0 0.0 129.0 -0.1;
    0.0 -1.0 2.0 -2.0 2.0 217.0 -0.5 -95.0 0.3;
    -1.0 0.0 0.0 2.0 0.0 158.0 0.0 -1.0 0.0;
    0.0 0.0 2.0 -2.0 1.0 129.0 0.1 -70.0 0.0;
    -1.0 0.0 2.0 0.0 2.0 123.0 0.0 -53.0 0.0;
    1.0 0.0 0.0 0.0 1.0 63.0 0.1 -33.0 0.0;
    0.0 0.0 0.0 2.0 0.0 63.0 0.0 -2.0 0.0;
    -1.0 0.0 2.0 2.0 2.0 -59.0 0.0 26.0 0.0;
    -1.0 0.0 0.0 0.0 1.0 -58.0 -0.1 32.0 0.0;
    1.0 0.0 2.0 0.0 1.0 -51.0 0.0 27.0 0.0;
    -2.0 0.0 0.0 2.0 0.0 -48.0 0.0 1.0 0.0;
    -2.0 0.0 2.0 0.0 1.0 46.0 0.0 -24.0 0.0;
    0.0 0.0 2.0 2.0 2.0 -38.0 0.0 16.0 0.0;
    2.0 0.0 2.0 0.0 2.0 -31.0 0.0 13.0 0.0;
    2.0 0.0 0.0 0.0 0.0 29.0 0.0 -1.0 0.0;
    1.0 0.0 2.0 -2.0 2.0 29.0 0.0 -12.0 0.0;
    0.0 0.0 2.0 0.0 0.0 26.0 0.0 -1.0 0.0;
    0.0 0.0 2.0 -2.0 0.0 -22.0 0.0 0.0 0.0;
    -1.0 0.0 2.0 0.0 1.0 21.0 0.0 -10.0 0.0;
    0.0 2.0 0.0 0.0 0.0 17.0 -0.1 0.0 0.0;
    0.0 2.0 2.0 -2.0 2.0 -16.0 0.1 7.0 0.0;
    -1.0 0.0 0.0 2.0 1.0 16.0 0.0 -8.0 0.0;
    0.0 1.0 0.0 0.0 1.0 -15.0 0.0 9.0 0.0;
    1.0 0.0 0.0 -2.0 1.0 -13.0 0.0 7.0 0.0;
    0.0 -1.0 0.0 0.0 1.0 -12.0 0.0 6.0 0.0;
    2.0 0.0 -2.0 0.0 0.0 11.0 0.0 0.0 0.0;
    -1.0 0.0 2.0 2.0 1.0 -10.0 0.0 5.0 0.0;
    1.0 0.0 2.0 2.0 2.0 -8.0 0.0 3.0 0.0;
    0.0 -1.0 2.0 0.0 2.0 -7.0 0.0 3.0 0.0;
    0.0 0.0 2.0 2.0 1.0 -7.0 0.0 3.0 0.0;
    1.0 1.0 0.0 -2.0 0.0 -7.0 0.0 0.0 0.0;
    0.0 1.0 2.0 0.0 2.0 7.0 0.0 -3.0 0.0;
    -2.0 0.0 0.0 2.0 1.0 -6.0 0.0 3.0 0.0;
    0.0 0.0 0.0 2.0 1.0 -6.0 0.0 3.0 0.0;
    2.0 0.0 2.0 -2.0 2.0 6.0 0.0 -3.0 0.0;
    1.0 0.0 0.0 2.0 0.0 6.0 0.0 0.0 0.0;
    1.0 0.0 2.0 -2.0 1.0 6.0 0.0 -3.0 0.0;
    0.0 0.0 0.0 -2.0 1.0 -5.0 0.0 3.0 0.0;
    0.0 -1.0 2.0 -2.0 1.0 -5.0 0.0 3.0 0.0;
    2.0 0.0 2.0 0.0 1.0 -5.0 0.0 3.0 0.0;
    1.0 -1.0 0.0 0.0 0.0 5.0 0.0 0.0 0.0;
    1.0 0.0 0.0 -1.0 0.0 -4.0 0.0 0.0 0.0;
    0.0 0.0 0.0 1.0 0.0 -4.0 0.0 0.0 0.0;
    0.0 1.0 0.0 -2.0 0.0 -4.0 0.0 0.0 0.0;
    1.0 0.0 -2.0 0.0 0.0 4.0 0.0 0.0 0.0;
    2.0 0.0 0.0 -2.0 1.0 4.0 0.0 -2.0 0.0;
    0.0 1.0 2.0 -2.0 1.0 4.0 0.0 -2.0 0.0;
    1.0 1.0 0.0 0.0 0.0 -3.0 0.0 0.0 0.0;
    1.0 -1.0 0.0 -1.0 0.0 -3.0 0.0 0.0 0.0;
    -1.0 -1.0 2.0 2.0 2.0 -3.0 0.0 1.0 0.0;
    0.0 -1.0 2.0 2.0 2.0 -3.0 0.0 1.0 0.0;
    1.0 -1.0 2.0 0.0 2.0 -3.0 0.0 1.0 0.0;
    3.0 0.0 2.0 0.0 2.0 -3.0 0.0 1.0 0.0;
    -2.0 0.0 2.0 0.0 2.0 -3.0 0.0 1.0 0.0;
    1.0 0.0 2.0 0.0 0.0 3.0 0.0 0.0 0.0;
    -1.0 0.0 2.0 4.0 2.0 -2.0 0.0 1.0 0.0;
    1.0 0.0 0.0 0.0 2.0 -2.0 0.0 1.0 0.0;
    -1.0 0.0 2.0 -2.0 1.0 -2.0 0.0 1.0 0.0;
    0.0 -2.0 2.0 -2.0 1.0 -2.0 0.0 1.0 0.0;
    -2.0 0.0 0.0 0.0 1.0 -2.0 0.0 1.0 0.0;
    2.0 0.0 0.0 0.0 1.0 2.0 0.0 -1.0 0.0;
    3.0 0.0 0.0 0.0 0.0 2.0 0.0 0.0 0.0;
    1.0 1.0 2.0 0.0 2.0 2.0 0.0 -1.0 0.0;
    0.0 0.0 2.0 1.0 2.0 2.0 0.0 -1.0 0.0;
    1.0 0.0 0.0 2.0 1.0 -1.0 0.0 0.0 0.0;
    1.0 0.0 2.0 2.0 1.0 -1.0 0.0 1.0 0.0;
    1.0 1.0 0.0 -2.0 1.0 -1.0 0.0 0.0 0.0;
    0.0 1.0 0.0 2.0 0.0 -1.0 0.0 0.0 0.0;
    0.0 1.0 2.0 -2.0 0.0 -1.0 0.0 0.0 0.0;
    0.0 1.0 -2.0 2.0 0.0 -1.0 0.0 0.0 0.0;
    1.0 0.0 -2.0 2.0 0.0 -1.0 0.0 0.0 0.0;
    1.0 0.0 -2.0 -2.0 0.0 -1.0 0.0 0.0 0.0;
    1.0 0.0 2.0 -2.0 0.0 -1.0 0.0 0.0 0.0;
    1.0 0.0 0.0 -4.0 0.0 -1.0 0.0 0.0 0.0;
    2.0 0.0 0.0 -4.0 0.0 -1.0 0.0 0.0 0.0;
    0.0 0.0 2.0 4.0 2.0 -1.0 0.0 0.0 0.0;
    0.0 0.0 2.0 -1.0 2.0 -1.0 0.0 0.0 0.0;
    -2.0 0.0 2.0 4.0 2.0 -1.0 0.0 1.0 0.0;
    2.0 0.0 2.0 2.0 2.0 -1.0 0.0 0.0 0.0;
    0.0 -1.0 2.0 0.0 1.0 -1.0 0.0 0.0 0.0;
    0.0 0.0 -2.0 0.0 1.0 -1.0 0.0 0.0 0.0;
    0.0 0.0 4.0 -2.0 2.0 1.0 0.0 0.0 0.0;
    0.0 1.0 0.0 0.0 2.0 1.0 0.0 0.0 0.0;
    1.0 1.0 2.0 -2.0 2.0 1.0 0.0 -1.0 0.0;
    3.0 0.0 2.0 -2.0 2.0 1.0 0.0 0.0 0.0;
    -2.0 0.0 2.0 2.0 2.0 1.0 0.0 -1.0 0.0;
    -1.0 0.0 0.0 0.0 2.0 1.0 0.0 -1.0 0.0;
    0.0 0.0 -2.0 2.0 1.0 1.0 0.0 0.0 0.0;
    0.0 1.0 2.0 0.0 1.0 1.0 0.0 0.0 0.0;
    -1.0 0.0 4.0 0.0 2.0 1.0 0.0 0.0 0.0;
    2.0 1.0 0.0 -2.0 0.0 1.0 0.0 0.0 0.0;
    2.0 0.0 0.0 2.0 0.0 1.0 0.0 0.0 0.0;
    2.0 0.0 2.0 -2.0 1.0 1.0 0.0 -1.0 0.0;
    2.0 0.0 -2.0 0.0 1.0 1.0 0.0 0.0 0.0;
    1.0 -1.0 0.0 -2.0 0.0 1.0 0.0 0.0 0.0;
    -1.0 0.0 0.0 1.0 1.0 1.0 0.0 0.0 0.0;
    -1.0 -1.0 0.0 2.0 1.0 1.0 0.0 0.0 0.0;
    0.0 1.0 0.0 1.0 0.0 1.0 0.0 0.0 0.0
]
const mtab = SA[31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
const mtab_leap = SA[31, 29, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
const cum_mtab = SA[0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334, 365]
const cum_mtab_leap = SA[0, 31, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335, 366]


const pos_inds = SA[1, 2, 3]
const vel_inds = SA[4, 5, 6]

"""
    DAT = dat(MJD::MJDate)

Return the ΔAT value for the given MJD.

The input MJD values are Modified Julian Date returned in two pieces, in the
usual SOFA manner, which is designed to preserve time resolution. The full 
Julian Date is available as a single number by adding the two components of the
vector. 

Requires an update with every new leap second.

Derived from SOFA's `iauDat`
"""
function dat(MJD::MJDate)
    T = promote_type(Float64, eltype(MJD))
    MJDbase = floor(sum(MJD.epoch))

    # if pre-UTC year, error out
    if MJDbase < changes[1, 1]
        error("Pre-UTC year")
    end

    index = findlast(MJDbase .>= @view changes[:, 1])

    if isnothing(index)
        error("Underflow, no data available")
    end

    DAT = convert(T, changes[index, 2])

    #if pre-1972, adjust for drift
    if MJDbase < 41317
        DAT += (sum(MJD.epoch) - drift[index, 1]) * drift[index, 2]
    end

    return DAT
end


"""
    dat = dat_datevec(dateVec)

Return the ΔAT value for the given date vector.

A date vector is a length 6 vector of floats with
[year, month, day, hour, minute, seconds]

Requires an update with every new leap second.

Derived from SOFA's `iauDat`
"""
function dat_datevec(dateVec::AbstractVector)
    _, MJD = datevec2jdate(dateVec)
    return dat(MJD)
end

export dut1
"""
    dut1 = dut1(JD::JulianDate)

Return the UTC-UT1 value for the given (M)JD date.

The input values are Julian Date returned in two pieces, in the usual SOFA
manner, which is designed to preserve time resolution. The full Julian Date is
available as a single number by adding the two components of the vector.
"""
function dut1(JD::JulianDate)
    useJD = JD isa MJDate ? JD.epoch : SA[JD.epoch[1] - JM0, JD.epoch[2]]

    date = floor(Int, useJD[1] + useJD[2])
    if date > maxEOP
        @info "The requested date is beyond the date range of loaded EOP values. Continuing with the EOP values at the last loaded date."
        date = maxEOP
    end

    return EOP[date].dUT1
end
# function dut1(JD::JulianDate)
#     useJD = JD isa MJDate ? copy(JD.epoch) : SA[JD.epoch[1] - JM0, JD.epoch[2]]
#
#     firstDate = EOP[1, :MJD] - 1
#     date = Int(floor(useJD[1] + useJD[2])) - firstDate
#     maxdate = size(EOP)[1]
#     if date > maxdate
#         @info "The requested date is beyond the date range of loaded EOP values. Continuing with the EOP values at the last loaded date."
#         date = maxdate
#     end
#
#     return EOP[date, :dUT1]
# end
