function smooth_f_ab_cd(ismajor::Bool, t::Float64, t1::Float64, t2::Float64, eps::Float64)
    return if ismajor
    ((((((2.0 * exp(1) ^ ((-3.0 * t - t1) - t2)) / 3.0 + (exp(1) ^ ((-3.0 * t - t1) - t2) * (-1.0 + exp(1) ^ ((5.0t) / 2.0))) / 15.0) + ((1.0 - exp(1) ^ -t1) * (-(if (eps + t1 >= t && t1 > 0.0) && t > eps
                                            -(((-4.0 + exp(1) ^ (3.0 * eps - 3.0t)) + 3.0 * exp(1) ^ (-eps + t)) / (4.0 - 4.0 * exp(1) ^ t1))
                                        else
                                            if t > eps && (t1 == 0.0 || eps + t1 < t && t1 <= 0.0) || (t1 < 0.0 && eps + t1 < t) && t < eps
                                                (((-(exp(1) ^ (3.0 * eps)) + exp(1) ^ (3.0t)) * (1.0 + exp(1) ^ t1)) * (1.0 + exp(1) ^ (2.0t1))) / (4.0 * exp(1) ^ (3.0t))
                                            else
                                                if t1 > 0.0 && eps + t1 < t
                                                    (-1.0 / 4.0) * (exp(1) ^ (3.0 * eps - 3.0t) * ((((1.0 - 4.0 * exp(1) ^ (-3.0 * eps + 3.0t)) + exp(1) ^ t1) + exp(1) ^ (2.0t1)) + exp(1) ^ (3.0t1)))
                                                else
                                                    if t1 < 0.0 && t <= eps + t1
                                                        ((sinh(t1) + sinh(2.0t1)) + sinh(3.0t1)) / 2.0
                                                    else
                                                        0.0
                                                    end
                                                end
                                            end
                                        end) + if (t1 >= eps + t && t1 > 0.0) && eps + t > 0.0
                                        -(((-4.0 + exp(1) ^ (-3.0 * (eps + t))) + 3.0 * exp(1) ^ (eps + t)) / (4.0 - 4.0 * exp(1) ^ t1))
                                    else
                                        if eps + t > 0.0 && (t1 == 0.0 || t1 < eps + t && t1 <= 0.0) || (t1 < 0.0 && t1 < eps + t) && eps + t < 0.0
                                            (((-1.0 + exp(1) ^ (3.0 * (eps + t))) * (1.0 + exp(1) ^ t1)) * (1.0 + exp(1) ^ (2.0t1))) / (4.0 * exp(1) ^ (3.0 * (eps + t)))
                                        else
                                            if t1 > 0.0 && t1 < eps + t
                                                ((-1.0 / 4.0) * ((((1.0 - 4.0 * exp(1) ^ (3.0 * (eps + t))) + exp(1) ^ t1) + exp(1) ^ (2.0t1)) + exp(1) ^ (3.0t1))) / exp(1) ^ (3.0 * (eps + t))
                                            else
                                                if t1 < 0.0 && eps + t <= t1
                                                    ((sinh(t1) + sinh(2.0t1)) + sinh(3.0t1)) / 2.0
                                                else
                                                    0.0
                                                end
                                            end
                                        end
                                    end)) / ((3.0 * exp(1) ^ t2) * eps)) + ((1.0 - exp(1) ^ -t1) * (if (t1 >= eps + t && t1 > 0.0) && eps + t > 0.0
                                    (((20.0 - 16.0 * exp(1) ^ ((-eps - t) / 2.0)) + exp(1) ^ (-3.0 * (eps + t))) - 5.0 * exp(1) ^ (eps + t)) / (20.0 - 20.0 * exp(1) ^ t1)
                                else
                                    if eps + t > 0.0 && (t1 == 0.0 || t1 < eps + t && t1 <= 0.0) || (t1 < 0.0 && t1 < eps + t) && eps + t < 0.0
                                        ((((((((((((((((((1.0 - 16.0 * exp(1) ^ ((5.0 * (eps + t)) / 2.0)) + 15.0 * exp(1) ^ (3.0 * (eps + t))) + 15.0 * exp(1) ^ (3.0 * (eps + t) + t1 / 2.0)) + exp(1) ^ (t1 / 2.0)) + exp(1) ^ t1) + exp(1) ^ ((3.0t1) / 2.0)) + exp(1) ^ (2.0t1)) + exp(1) ^ ((5.0t1) / 2.0)) + exp(1) ^ (3.0t1)) + exp(1) ^ ((7.0t1) / 2.0)) - exp(1) ^ (3.0 * ((eps + t) + t1))) - 16.0 * exp(1) ^ ((5.0 * (eps + t)) / 2.0 + t1)) + 15.0 * exp(1) ^ (3.0 * (eps + t) + t1)) - 16.0 * exp(1) ^ ((5.0 * (eps + t) + t1) / 2.0)) - exp(1) ^ (3.0 * (eps + t) + (3.0t1) / 2.0)) - exp(1) ^ (3.0 * (eps + t) + 2.0t1)) - exp(1) ^ (3.0 * (eps + t) + (5.0t1) / 2.0)) - exp(1) ^ (3.0 * (eps + t) + (7.0t1) / 2.0)) / ((20.0 * exp(1) ^ (3.0 * (eps + t))) * (1.0 + exp(1) ^ (t1 / 2.0)))
                                    else
                                        if t1 > 0.0 && t1 < eps + t
                                            ((((((((((((1.0 - 16.0 * exp(1) ^ ((5.0 * (eps + t)) / 2.0)) + 20.0 * exp(1) ^ (3.0 * (eps + t))) + 20.0 * exp(1) ^ (3.0 * (eps + t) + t1 / 2.0)) + exp(1) ^ (t1 / 2.0)) + exp(1) ^ t1) + exp(1) ^ ((3.0t1) / 2.0)) + exp(1) ^ (2.0t1)) + exp(1) ^ ((5.0t1) / 2.0)) + exp(1) ^ (3.0t1)) + exp(1) ^ ((7.0t1) / 2.0)) - 16.0 * exp(1) ^ ((5.0 * (eps + t)) / 2.0 + t1)) - 16.0 * exp(1) ^ ((5.0 * (eps + t) + t1) / 2.0)) / ((20.0 * exp(1) ^ (3.0 * (eps + t))) * (1.0 + exp(1) ^ (t1 / 2.0)))
                                        else
                                            if t1 < 0.0 && eps + t <= t1
                                                ((((16.0 * sinh(t1 / 2.0) - sinh(t1)) - sinh(2.0t1)) - sinh(3.0t1)) - 8.0 * tanh(t1 / 4.0)) / 10.0
                                            else
                                                0.0
                                            end
                                        end
                                    end
                                end - if (eps + t1 >= t && t1 > 0.0) && t > eps
                                    ((-1.0 / 20.0) * (((20.0 + exp(1) ^ (3.0 * eps - 3.0t)) - 16.0 * exp(1) ^ ((eps - t) / 2.0)) - 5.0 * exp(1) ^ (-eps + t))) / (-1.0 + exp(1) ^ t1)
                                else
                                    if t > eps && (t1 == 0.0 || eps + t1 < t && t1 <= 0.0) || (t1 < 0.0 && eps + t1 < t) && t < eps
                                        ((((((((((((((((((15.0 + exp(1) ^ (3.0 * eps - 3.0t)) - 16.0 * exp(1) ^ ((eps - t) / 2.0)) + exp(1) ^ ((3.0 * eps - 3.0t) + t1 / 2.0)) + 15.0 * exp(1) ^ (t1 / 2.0)) + 15.0 * exp(1) ^ t1) - exp(1) ^ ((3.0t1) / 2.0)) - exp(1) ^ (2.0t1)) - exp(1) ^ ((5.0t1) / 2.0)) - exp(1) ^ (3.0t1)) - exp(1) ^ ((7.0t1) / 2.0)) + exp(1) ^ ((3.0 * eps - 3.0t) + t1)) - 16.0 * exp(1) ^ (((eps - t) + t1) / 2.0)) + exp(1) ^ (3.0 * ((eps - t) + t1))) - 16.0 * exp(1) ^ ((eps / 2.0 - t / 2.0) + t1)) + exp(1) ^ ((3.0 * eps - 3.0t) + (3.0t1) / 2.0)) + exp(1) ^ ((3.0 * eps - 3.0t) + 2.0t1)) + exp(1) ^ ((3.0 * eps - 3.0t) + (5.0t1) / 2.0)) + exp(1) ^ ((3.0 * eps - 3.0t) + (7.0t1) / 2.0)) / (20.0 * (1.0 + exp(1) ^ (t1 / 2.0)))
                                    else
                                        if t1 > 0.0 && eps + t1 < t
                                            (exp(1) ^ (3.0 * eps - 3.0t) * ((((((((((((1.0 - 16.0 * exp(1) ^ ((5.0 * (-eps + t)) / 2.0)) + 20.0 * exp(1) ^ (-3.0 * eps + 3.0t)) + 20.0 * exp(1) ^ ((-3.0 * eps + 3.0t) + t1 / 2.0)) + exp(1) ^ (t1 / 2.0)) + exp(1) ^ t1) + exp(1) ^ ((3.0t1) / 2.0)) + exp(1) ^ (2.0t1)) + exp(1) ^ ((5.0t1) / 2.0)) + exp(1) ^ (3.0t1)) + exp(1) ^ ((7.0t1) / 2.0)) - 16.0 * exp(1) ^ (((-5.0 * eps + 5.0t) + t1) / 2.0)) - 16.0 * exp(1) ^ ((5.0 * (-eps + t)) / 2.0 + t1))) / (20.0 * (1.0 + exp(1) ^ (t1 / 2.0)))
                                        else
                                            if t1 < 0.0 && t <= eps + t1
                                                ((((16.0 * sinh(t1 / 2.0) - sinh(t1)) - sinh(2.0t1)) - sinh(3.0t1)) - 8.0 * tanh(t1 / 4.0)) / 10.0
                                            else
                                                0.0
                                            end
                                        end
                                    end
                                end)) / ((6.0 * exp(1) ^ t2) * eps)) + ((1.0 - exp(1) ^ -t2) * (-(if (eps + t2 >= t && t2 > 0.0) && t > eps
                                    -(((-4.0 + exp(1) ^ (3.0 * eps - 3.0t)) + 3.0 * exp(1) ^ (-eps + t)) / (4.0 - 4.0 * exp(1) ^ t2))
                                else
                                    if t > eps && (t2 == 0.0 || eps + t2 < t && t2 <= 0.0) || (t2 < 0.0 && eps + t2 < t) && t < eps
                                        (((-(exp(1) ^ (3.0 * eps)) + exp(1) ^ (3.0t)) * (1.0 + exp(1) ^ t2)) * (1.0 + exp(1) ^ (2.0t2))) / (4.0 * exp(1) ^ (3.0t))
                                    else
                                        if t2 > 0.0 && eps + t2 < t
                                            (-1.0 / 4.0) * (exp(1) ^ (3.0 * eps - 3.0t) * ((((1.0 - 4.0 * exp(1) ^ (-3.0 * eps + 3.0t)) + exp(1) ^ t2) + exp(1) ^ (2.0t2)) + exp(1) ^ (3.0t2)))
                                        else
                                            if t2 < 0.0 && t <= eps + t2
                                                ((sinh(t2) + sinh(2.0t2)) + sinh(3.0t2)) / 2.0
                                            else
                                                0.0
                                            end
                                        end
                                    end
                                end) + if (t2 >= eps + t && t2 > 0.0) && eps + t > 0.0
                                -(((-4.0 + exp(1) ^ (-3.0 * (eps + t))) + 3.0 * exp(1) ^ (eps + t)) / (4.0 - 4.0 * exp(1) ^ t2))
                            else
                                if eps + t > 0.0 && (t2 == 0.0 || t2 < eps + t && t2 <= 0.0) || (t2 < 0.0 && t2 < eps + t) && eps + t < 0.0
                                    (((-1.0 + exp(1) ^ (3.0 * (eps + t))) * (1.0 + exp(1) ^ t2)) * (1.0 + exp(1) ^ (2.0t2))) / (4.0 * exp(1) ^ (3.0 * (eps + t)))
                                else
                                    if t2 > 0.0 && t2 < eps + t
                                        ((-1.0 / 4.0) * ((((1.0 - 4.0 * exp(1) ^ (3.0 * (eps + t))) + exp(1) ^ t2) + exp(1) ^ (2.0t2)) + exp(1) ^ (3.0t2))) / exp(1) ^ (3.0 * (eps + t))
                                    else
                                        if t2 < 0.0 && eps + t <= t2
                                            ((sinh(t2) + sinh(2.0t2)) + sinh(3.0t2)) / 2.0
                                        else
                                            0.0
                                        end
                                    end
                                end
                            end)) / ((3.0 * exp(1) ^ t1) * eps)) + ((1.0 - exp(1) ^ -t2) * (if (t2 >= eps + t && t2 > 0.0) && eps + t > 0.0
                            (((20.0 - 16.0 * exp(1) ^ ((-eps - t) / 2.0)) + exp(1) ^ (-3.0 * (eps + t))) - 5.0 * exp(1) ^ (eps + t)) / (20.0 - 20.0 * exp(1) ^ t2)
                        else
                            if eps + t > 0.0 && (t2 == 0.0 || t2 < eps + t && t2 <= 0.0) || (t2 < 0.0 && t2 < eps + t) && eps + t < 0.0
                                ((((((((((((((((((1.0 - 16.0 * exp(1) ^ ((5.0 * (eps + t)) / 2.0)) + 15.0 * exp(1) ^ (3.0 * (eps + t))) + 15.0 * exp(1) ^ (3.0 * (eps + t) + t2 / 2.0)) + exp(1) ^ (t2 / 2.0)) + exp(1) ^ t2) + exp(1) ^ ((3.0t2) / 2.0)) + exp(1) ^ (2.0t2)) + exp(1) ^ ((5.0t2) / 2.0)) + exp(1) ^ (3.0t2)) + exp(1) ^ ((7.0t2) / 2.0)) - exp(1) ^ (3.0 * ((eps + t) + t2))) - 16.0 * exp(1) ^ ((5.0 * (eps + t)) / 2.0 + t2)) + 15.0 * exp(1) ^ (3.0 * (eps + t) + t2)) - 16.0 * exp(1) ^ ((5.0 * (eps + t) + t2) / 2.0)) - exp(1) ^ (3.0 * (eps + t) + (3.0t2) / 2.0)) - exp(1) ^ (3.0 * (eps + t) + 2.0t2)) - exp(1) ^ (3.0 * (eps + t) + (5.0t2) / 2.0)) - exp(1) ^ (3.0 * (eps + t) + (7.0t2) / 2.0)) / ((20.0 * exp(1) ^ (3.0 * (eps + t))) * (1.0 + exp(1) ^ (t2 / 2.0)))
                            else
                                if t2 > 0.0 && t2 < eps + t
                                    ((((((((((((1.0 - 16.0 * exp(1) ^ ((5.0 * (eps + t)) / 2.0)) + 20.0 * exp(1) ^ (3.0 * (eps + t))) + 20.0 * exp(1) ^ (3.0 * (eps + t) + t2 / 2.0)) + exp(1) ^ (t2 / 2.0)) + exp(1) ^ t2) + exp(1) ^ ((3.0t2) / 2.0)) + exp(1) ^ (2.0t2)) + exp(1) ^ ((5.0t2) / 2.0)) + exp(1) ^ (3.0t2)) + exp(1) ^ ((7.0t2) / 2.0)) - 16.0 * exp(1) ^ ((5.0 * (eps + t)) / 2.0 + t2)) - 16.0 * exp(1) ^ ((5.0 * (eps + t) + t2) / 2.0)) / ((20.0 * exp(1) ^ (3.0 * (eps + t))) * (1.0 + exp(1) ^ (t2 / 2.0)))
                                else
                                    if t2 < 0.0 && eps + t <= t2
                                        ((((16.0 * sinh(t2 / 2.0) - sinh(t2)) - sinh(2.0t2)) - sinh(3.0t2)) - 8.0 * tanh(t2 / 4.0)) / 10.0
                                    else
                                        0.0
                                    end
                                end
                            end
                        end - if (eps + t2 >= t && t2 > 0.0) && t > eps
                            ((-1.0 / 20.0) * (((20.0 + exp(1) ^ (3.0 * eps - 3.0t)) - 16.0 * exp(1) ^ ((eps - t) / 2.0)) - 5.0 * exp(1) ^ (-eps + t))) / (-1.0 + exp(1) ^ t2)
                        else
                            if t > eps && (t2 == 0.0 || eps + t2 < t && t2 <= 0.0) || (t2 < 0.0 && eps + t2 < t) && t < eps
                                ((((((((((((((((((15.0 + exp(1) ^ (3.0 * eps - 3.0t)) - 16.0 * exp(1) ^ ((eps - t) / 2.0)) + exp(1) ^ ((3.0 * eps - 3.0t) + t2 / 2.0)) + 15.0 * exp(1) ^ (t2 / 2.0)) + 15.0 * exp(1) ^ t2) - exp(1) ^ ((3.0t2) / 2.0)) - exp(1) ^ (2.0t2)) - exp(1) ^ ((5.0t2) / 2.0)) - exp(1) ^ (3.0t2)) - exp(1) ^ ((7.0t2) / 2.0)) + exp(1) ^ ((3.0 * eps - 3.0t) + t2)) - 16.0 * exp(1) ^ (((eps - t) + t2) / 2.0)) + exp(1) ^ (3.0 * ((eps - t) + t2))) - 16.0 * exp(1) ^ ((eps / 2.0 - t / 2.0) + t2)) + exp(1) ^ ((3.0 * eps - 3.0t) + (3.0t2) / 2.0)) + exp(1) ^ ((3.0 * eps - 3.0t) + 2.0t2)) + exp(1) ^ ((3.0 * eps - 3.0t) + (5.0t2) / 2.0)) + exp(1) ^ ((3.0 * eps - 3.0t) + (7.0t2) / 2.0)) / (20.0 * (1.0 + exp(1) ^ (t2 / 2.0)))
                            else
                                if t2 > 0.0 && eps + t2 < t
                                    (exp(1) ^ (3.0 * eps - 3.0t) * ((((((((((((1.0 - 16.0 * exp(1) ^ ((5.0 * (-eps + t)) / 2.0)) + 20.0 * exp(1) ^ (-3.0 * eps + 3.0t)) + 20.0 * exp(1) ^ ((-3.0 * eps + 3.0t) + t2 / 2.0)) + exp(1) ^ (t2 / 2.0)) + exp(1) ^ t2) + exp(1) ^ ((3.0t2) / 2.0)) + exp(1) ^ (2.0t2)) + exp(1) ^ ((5.0t2) / 2.0)) + exp(1) ^ (3.0t2)) + exp(1) ^ ((7.0t2) / 2.0)) - 16.0 * exp(1) ^ (((-5.0 * eps + 5.0t) + t2) / 2.0)) - 16.0 * exp(1) ^ ((5.0 * (-eps + t)) / 2.0 + t2))) / (20.0 * (1.0 + exp(1) ^ (t2 / 2.0)))
                                else
                                    if t2 < 0.0 && t <= eps + t2
                                        ((((16.0 * sinh(t2 / 2.0) - sinh(t2)) - sinh(2.0t2)) - sinh(3.0t2)) - 8.0 * tanh(t2 / 4.0)) / 10.0
                                    else
                                        0.0
                                    end
                                end
                            end
                        end)) / ((6.0 * exp(1) ^ t1) * eps)) + (((1.0 - exp(1) ^ -t1) * (1.0 - exp(1) ^ -t2)) * (-(if (min(t1, t2) <= 0.0 && ((((eps != t && ((eps < t || eps + min(t1, t2) < t) || max(t1, t2) <= 0.0)) && (eps < t || (eps + max(t1, t2)) + min(t1, t2) < t)) && max(t1, t2) + min(t1, t2) < 0.0) && ((eps + max(t1, t2)) + min(t1, t2) < t || max(t1, t2) <= 0.0) || (max(t1, t2) + min(t1, t2) == 0.0 && t > eps) && eps + min(t1, t2) <= t) || min(t1, t2) == 0.0 && ((max(t1, t2) + min(t1, t2) == 0.0 && t > eps || eps < t && max(t1, t2) <= 0.0) || (max(t1, t2) < 0.0 && (eps + max(t1, t2)) + min(t1, t2) < t) && t < eps)) || (min(t1, t2) > max(t1, t2) && max(t1, t2) <= 0.0) && ((t > eps && min(t1, t2) >= 0.0) && (max(t1, t2) + min(t1, t2) == 0.0 || (eps + max(t1, t2)) + min(t1, t2) < t && max(t1, t2) + min(t1, t2) <= 0.0) || (max(t1, t2) + min(t1, t2) < 0.0 && (eps + max(t1, t2)) + min(t1, t2) < t) && t < eps)
                            (((4.0 * (-(exp(1) ^ (eps / 2.0)) + exp(1) ^ (t / 2.0))) * ((1.0 + exp(1) ^ (max(t1, t2) / 2.0)) + exp(1) ^ max(t1, t2))) * ((1.0 + exp(1) ^ (min(t1, t2) / 2.0)) + exp(1) ^ min(t1, t2))) / (((9.0 * exp(1) ^ (t / 2.0)) * (1.0 + exp(1) ^ (max(t1, t2) / 2.0))) * (1.0 + exp(1) ^ (min(t1, t2) / 2.0)))
                        else
                            if (eps + max(t1, t2)) + min(t1, t2) >= t && ((max(t1, t2) + min(t1, t2) > 0.0 && t > eps) && (min(t1, t2) == 0.0 || min(t1, t2) <= 0.0 && eps + min(t1, t2) <= t) || ((min(t1, t2) < 0.0 && max(t1, t2) + min(t1, t2) >= 0.0) && t < eps) && eps + min(t1, t2) <= t) || ((max(t1, t2) + min(t1, t2) == 0.0 && min(t1, t2) < 0.0) && t < eps) && eps + min(t1, t2) <= t
                                ((exp(1) ^ ((eps - t) / 2.0) * (-1.0 + exp(1) ^ ((-eps + t) / 2.0))) * (((4.0 - 4.0 * exp(1) ^ ((3.0 * min(t1, t2)) / 2.0)) + (3.0 * exp(1) ^ ((-eps + t) / 2.0)) * min(t1, t2)) + (3.0 * exp(1) ^ (-eps + t)) * min(t1, t2))) / ((9.0 * (-1.0 + exp(1) ^ max(t1, t2))) * (-1.0 + exp(1) ^ min(t1, t2)))
                            else
                                if (((min(t1, t2) < max(t1, t2) && eps + min(t1, t2) < t) && min(t1, t2) > 0.0) && max(t1, t2) > 0.0) && t <= eps + max(t1, t2)
                                    ((((9.0 - 4.0 * exp(1) ^ ((eps - t) / 2.0)) - 9.0 * exp(1) ^ min(t1, t2)) + 4.0 * exp(1) ^ (((eps - t) + 3.0 * min(t1, t2)) / 2.0)) + (3.0 * exp(1) ^ (-eps + t)) * min(t1, t2)) / ((9.0 * (-1.0 + exp(1) ^ max(t1, t2))) * (-1.0 + exp(1) ^ min(t1, t2)))
                                else
                                    if ((((((min(t1, t2) >= max(t1, t2) || eps + min(t1, t2) >= t) && (min(t1, t2) < max(t1, t2) || max(t1, t2) > 0.0)) && eps + max(t1, t2) >= t) && (eps + max(t1, t2)) + min(t1, t2) >= t) && min(t1, t2) > 0.0) && max(t1, t2) + min(t1, t2) > 0.0) && t > eps
                                        (exp(1) ^ (-eps - t / 2.0) * ((-4.0 * exp(1) ^ ((3.0 * eps) / 2.0) + 9.0 * exp(1) ^ (eps + t / 2.0)) + exp(1) ^ ((3.0t) / 2.0) * ((-5.0 - 3.0 * eps) + 3.0t))) / ((9.0 * (-1.0 + exp(1) ^ max(t1, t2))) * (-1.0 + exp(1) ^ min(t1, t2)))
                                    else
                                        if ((((min(t1, t2) < max(t1, t2) && eps + min(t1, t2) < t) && eps + max(t1, t2) < t) && min(t1, t2) > 0.0) && max(t1, t2) > 0.0) && t <= (eps + max(t1, t2)) + min(t1, t2)
                                            (exp(1) ^ (-eps - t / 2.0) * ((((((-4.0 * exp(1) ^ ((3.0 * eps) / 2.0) + 9.0 * exp(1) ^ (eps + t / 2.0)) + 4.0 * exp(1) ^ ((3.0 * (eps + max(t1, t2))) / 2.0)) - 9.0 * exp(1) ^ ((eps + t / 2.0) + max(t1, t2))) + 4.0 * exp(1) ^ ((3.0 * (eps + min(t1, t2))) / 2.0)) - 9.0 * exp(1) ^ ((eps + t / 2.0) + min(t1, t2))) + exp(1) ^ ((3.0t) / 2.0) * ((((5.0 + 3.0 * eps) - 3.0t) + 3.0 * max(t1, t2)) + 3.0 * min(t1, t2)))) / ((9.0 * (-1.0 + exp(1) ^ max(t1, t2))) * (-1.0 + exp(1) ^ min(t1, t2)))
                                        else
                                            if (((eps + max(t1, t2) < t && min(t1, t2) > 0.0) && max(t1, t2) > 0.0) && max(t1, t2) <= min(t1, t2)) && t <= (eps + max(t1, t2)) + min(t1, t2)
                                                (exp(1) ^ (((-2.0 * eps - t) - max(t1, t2)) / 2.0) * ((((((((((((((((-4.0 * exp(1) ^ ((3.0 * (eps + max(t1, t2))) / 2.0) + 4.0 * exp(1) ^ ((3.0 * eps + max(t1, t2)) / 2.0)) + 4.0 * exp(1) ^ ((eps + t / 2.0) + max(t1, t2))) - 9.0 * exp(1) ^ (((2.0 * eps + t) + max(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ ((3.0 * eps) / 2.0 + 2.0 * max(t1, t2))) + 4.0 * exp(1) ^ ((3.0 * eps) / 2.0 + 3.0 * max(t1, t2))) - 4.0 * exp(1) ^ ((eps + t / 2.0) + min(t1, t2))) + 9.0 * exp(1) ^ (((eps + t / 2.0) + max(t1, t2) / 2.0) + min(t1, t2))) + 4.0 * exp(1) ^ ((3.0 * ((eps + max(t1, t2)) + min(t1, t2))) / 2.0)) + 4.0 * exp(1) ^ ((eps + t / 2.0) + (3.0 * min(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ (((eps + t / 2.0) + max(t1, t2)) + (3.0 * min(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ (((3.0 * eps + max(t1, t2)) + 3.0 * min(t1, t2)) / 2.0)) + exp(1) ^ (((eps + t / 2.0) + (3.0 * max(t1, t2)) / 2.0) + min(t1, t2)) * (-5.0 + 3.0 * max(t1, t2))) - (3.0 * exp(1) ^ ((eps + t / 2.0) + (5.0 * max(t1, t2)) / 2.0)) * (3.0 + min(t1, t2))) + exp(1) ^ ((eps + t / 2.0) + (3.0 * max(t1, t2)) / 2.0) * ((14.0 - 3.0 * max(t1, t2)) + 3.0 * min(t1, t2))) + exp(1) ^ ((3.0 * (t + max(t1, t2))) / 2.0) * ((((5.0 + 3.0 * eps) - 3.0t) + 3.0 * max(t1, t2)) + 3.0 * min(t1, t2))) - exp(1) ^ ((3.0t + max(t1, t2)) / 2.0) * ((((5.0 + 3.0 * eps) - 3.0t) + 3.0 * max(t1, t2)) + 3.0 * min(t1, t2)))) / ((9.0 * (-1.0 + exp(1) ^ max(t1, t2)) ^ 2.0) * (-1.0 + exp(1) ^ min(t1, t2)))
                                            else
                                                if ((eps + min(t1, t2) > t && min(t1, t2) < 0.0) && t <= eps) && (max(t1, t2) + min(t1, t2) == 0.0 || max(t1, t2) + min(t1, t2) >= 0.0 && (eps + max(t1, t2)) + min(t1, t2) >= t)
                                                    ((-1.0 + coth(max(t1, t2) / 2.0)) * (3.0 * min(t1, t2) - (4.0 * sech(min(t1, t2) / 4.0)) * sinh((3.0 * min(t1, t2)) / 4.0))) / 18.0
                                                else
                                                    if ((min(t1, t2) > 0.0 && max(t1, t2) > 0.0) && min(t1, t2) < max(t1, t2)) && (eps + max(t1, t2)) + min(t1, t2) < t
                                                        ((((((((((((-4.0 * exp(1) ^ (eps / 2.0) + 9.0 * exp(1) ^ (t / 2.0)) - 4.0 * exp(1) ^ (eps / 2.0 + max(t1, t2))) - 4.0 * exp(1) ^ ((eps + max(t1, t2)) / 2.0)) + 9.0 * exp(1) ^ ((t + max(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ (eps / 2.0 + min(t1, t2))) - 4.0 * exp(1) ^ ((eps + min(t1, t2)) / 2.0)) + 9.0 * exp(1) ^ ((t + min(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ ((eps / 2.0 + max(t1, t2)) + min(t1, t2))) - 4.0 * exp(1) ^ (((eps + max(t1, t2)) + min(t1, t2)) / 2.0)) + 9.0 * exp(1) ^ (((t + max(t1, t2)) + min(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ (((eps + 2.0 * max(t1, t2)) + min(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ (((eps + max(t1, t2)) + 2.0 * min(t1, t2)) / 2.0)) / (((9.0 * exp(1) ^ (t / 2.0)) * (1.0 + exp(1) ^ (max(t1, t2) / 2.0))) * (1.0 + exp(1) ^ (min(t1, t2) / 2.0)))
                                                    else
                                                        if (max(t1, t2) + min(t1, t2) > 0.0 && (eps + max(t1, t2)) + min(t1, t2) < t) && (min(t1, t2) == 0.0 || min(t1, t2) <= 0.0 && eps <= t)
                                                            ((((((((4.0 - 4.0 * exp(1) ^ ((eps - t) / 2.0)) + 4.0 * exp(1) ^ (((eps - t) + 3.0 * max(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ (max(t1, t2) - min(t1, t2) / 2.0)) - 4.0 * exp(1) ^ ((3.0 * min(t1, t2)) / 2.0)) + 4.0 * exp(1) ^ (((eps - t) + 3.0 * min(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ ((((eps - t) + 3.0 * max(t1, t2)) + 3.0 * min(t1, t2)) / 2.0)) - 3.0 * min(t1, t2)) + exp(1) ^ (max(t1, t2) + min(t1, t2)) * (4.0 + 3.0 * min(t1, t2))) / ((9.0 * (-1.0 + exp(1) ^ max(t1, t2))) * (-1.0 + exp(1) ^ min(t1, t2)))
                                                        else
                                                            if ((min(t1, t2) > 0.0 && max(t1, t2) > 0.0) && max(t1, t2) <= min(t1, t2)) && (eps + max(t1, t2)) + min(t1, t2) < t
                                                                (exp(1) ^ ((-t - max(t1, t2)) / 2.0) * (((((((((((((((((4.0 * exp(1) ^ ((eps + max(t1, t2)) / 2.0) + 4.0 * exp(1) ^ (t / 2.0 + max(t1, t2))) - 9.0 * exp(1) ^ ((t + max(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ (eps / 2.0 + 2.0 * max(t1, t2))) + 4.0 * exp(1) ^ (eps / 2.0 + 3.0 * max(t1, t2))) - 4.0 * exp(1) ^ ((eps + 3.0 * max(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ (t / 2.0 + min(t1, t2))) + 9.0 * exp(1) ^ ((t / 2.0 + (5.0 * max(t1, t2)) / 2.0) + min(t1, t2))) - 4.0 * exp(1) ^ ((t / 2.0 + max(t1, t2)) + (3.0 * min(t1, t2)) / 2.0)) + 9.0 * exp(1) ^ (((t + max(t1, t2)) + 2.0 * min(t1, t2)) / 2.0)) + 4.0 * exp(1) ^ ((t + 3.0 * min(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ (((eps + max(t1, t2)) + 3.0 * min(t1, t2)) / 2.0)) + 4.0 * exp(1) ^ (((eps + 4.0 * max(t1, t2)) + 3.0 * min(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ (((eps + 6.0 * max(t1, t2)) + 3.0 * min(t1, t2)) / 2.0)) + 4.0 * exp(1) ^ ((eps + 3.0 * (max(t1, t2) + min(t1, t2))) / 2.0)) + exp(1) ^ ((t / 2.0 + (3.0 * max(t1, t2)) / 2.0) + min(t1, t2)) * (-14.0 + 3.0 * max(t1, t2))) - (3.0 * exp(1) ^ ((t + 5.0 * max(t1, t2)) / 2.0)) * (3.0 + min(t1, t2))) + exp(1) ^ ((t + 3.0 * max(t1, t2)) / 2.0) * ((14.0 - 3.0 * max(t1, t2)) + 3.0 * min(t1, t2)))) / ((9.0 * (-1.0 + exp(1) ^ max(t1, t2)) ^ 2.0) * (-1.0 + exp(1) ^ min(t1, t2)))
                                                            else
                                                                if max(t1, t2) < 0.0 && (min(t1, t2) == 0.0 && t <= (eps + max(t1, t2)) + min(t1, t2) || (min(t1, t2) >= 0.0 && max(t1, t2) + min(t1, t2) < 0.0) && t <= eps + max(t1, t2)) || max(t1, t2) + min(t1, t2) < 0.0 && (t <= eps && (((eps + max(t1, t2)) + min(t1, t2) == t && eps + min(t1, t2) < t) && min(t1, t2) <= 0.0 || (min(t1, t2) > max(t1, t2) && (eps + max(t1, t2)) + min(t1, t2) >= t) && max(t1, t2) <= 0.0) || (min(t1, t2) <= 0.0 && max(t1, t2) <= 0.0) && t <= (eps + max(t1, t2)) + min(t1, t2))
                                                                    (((2.0 * (1.0 + 2.0 * cosh(max(t1, t2) / 2.0))) * (1.0 + 2.0 * cosh(min(t1, t2) / 2.0))) * (tanh(max(t1, t2) / 4.0) + tanh(min(t1, t2) / 4.0))) / 9.0
                                                                else
                                                                    if ((min(t1, t2) < 0.0 && max(t1, t2) > 0.0) && max(t1, t2) + min(t1, t2) < 0.0) && t <= eps + min(t1, t2)
                                                                        (((((((((4.0 + 4.0 * exp(1) ^ (max(t1, t2) / 2.0)) - 4.0 * exp(1) ^ (max(t1, t2) + min(t1, t2) / 2.0)) - 4.0 * exp(1) ^ (min(t1, t2) / 2.0)) + 4.0 * exp(1) ^ (2.0 * min(t1, t2))) - 4.0 * exp(1) ^ ((max(t1, t2) + min(t1, t2)) / 2.0)) + 4.0 * exp(1) ^ (max(t1, t2) / 2.0 + 2.0 * min(t1, t2))) + 4.0 * exp(1) ^ (max(t1, t2) + 2.0 * min(t1, t2))) - exp(1) ^ ((3.0 * min(t1, t2)) / 2.0) * (4.0 + 3.0 * min(t1, t2))) - exp(1) ^ ((max(t1, t2) + 3.0 * min(t1, t2)) / 2.0) * (4.0 + 3.0 * min(t1, t2))) / (((9.0 * exp(1) ^ (min(t1, t2) / 2.0)) * (1.0 + exp(1) ^ (max(t1, t2) / 2.0))) * (-1.0 + exp(1) ^ min(t1, t2)))
                                                                    else
                                                                        if ((((min(t1, t2) < 0.0 && max(t1, t2) + min(t1, t2) < 0.0) && eps + min(t1, t2) < t) && (eps + max(t1, t2)) + min(t1, t2) > t) && max(t1, t2) > 0.0) && t <= eps
                                                                            ((((((((4.0 - 4.0 * exp(1) ^ ((eps - t) / 2.0)) - 4.0 * exp(1) ^ ((3.0 * max(t1, t2)) / 2.0)) + 4.0 * exp(1) ^ (max(t1, t2) - min(t1, t2) / 2.0)) - 4.0 * exp(1) ^ ((3.0 * min(t1, t2)) / 2.0)) + 4.0 * exp(1) ^ ((3.0 * (max(t1, t2) + min(t1, t2))) / 2.0)) + 4.0 * exp(1) ^ (((eps - t) + 3.0 * min(t1, t2)) / 2.0)) + (3.0 * exp(1) ^ (-eps + t)) * min(t1, t2)) - exp(1) ^ (max(t1, t2) + min(t1, t2)) * (4.0 + 3.0 * min(t1, t2))) / ((9.0 * (-1.0 + exp(1) ^ max(t1, t2))) * (-1.0 + exp(1) ^ min(t1, t2)))
                                                                        else
                                                                            0.0
                                                                        end
                                                                    end
                                                                end
                                                            end
                                                        end
                                                    end
                                                end
                                            end
                                        end
                                    end
                                end
                            end
                        end) + if (min(t1, t2) == 0.0 && (eps + t > 0.0 && (max(t1, t2) + min(t1, t2) == 0.0 || max(t1, t2) <= 0.0) || (max(t1, t2) < 0.0 && max(t1, t2) + min(t1, t2) < eps + t) && eps + t < 0.0) || eps + t > 0.0 && ((max(t1, t2) + min(t1, t2) == 0.0 && ((min(t1, t2) > max(t1, t2) && min(t1, t2) >= 0.0) && max(t1, t2) <= 0.0 || eps + t >= min(t1, t2) && min(t1, t2) <= 0.0) || max(t1, t2) <= 0.0 && (((min(t1, t2) > max(t1, t2) && eps + t > max(t1, t2) + min(t1, t2)) && min(t1, t2) >= 0.0) && max(t1, t2) + min(t1, t2) <= 0.0 || max(t1, t2) + min(t1, t2) < 0.0 && min(t1, t2) <= 0.0)) || (max(t1, t2) + min(t1, t2) < 0.0 && max(t1, t2) + min(t1, t2) < eps + t) && min(t1, t2) <= 0.0)) || ((eps + t > max(t1, t2) + min(t1, t2) && max(t1, t2) + min(t1, t2) < 0.0) && eps + t < 0.0) && (min(t1, t2) <= 0.0 && (max(t1, t2) <= 0.0 || eps + t > min(t1, t2)) || min(t1, t2) > max(t1, t2) && max(t1, t2) <= 0.0)
                        ((((4.0 * exp(1) ^ ((-eps - t) / 2.0)) * (-1.0 + exp(1) ^ ((eps + t) / 2.0))) * ((1.0 + exp(1) ^ (max(t1, t2) / 2.0)) + exp(1) ^ max(t1, t2))) * ((1.0 + exp(1) ^ (min(t1, t2) / 2.0)) + exp(1) ^ min(t1, t2))) / ((9.0 * (1.0 + exp(1) ^ (max(t1, t2) / 2.0))) * (1.0 + exp(1) ^ (min(t1, t2) / 2.0)))
                    else
                        if eps + t <= max(t1, t2) + min(t1, t2) && ((max(t1, t2) + min(t1, t2) > 0.0 && eps + t > 0.0) && (min(t1, t2) == 0.0 || eps + t >= min(t1, t2) && min(t1, t2) <= 0.0) || ((min(t1, t2) < 0.0 && max(t1, t2) + min(t1, t2) >= 0.0) && eps + t < 0.0) && eps + t >= min(t1, t2)) || ((max(t1, t2) + min(t1, t2) == 0.0 && min(t1, t2) < 0.0) && eps + t < 0.0) && eps + t >= min(t1, t2)
                            ((exp(1) ^ ((-eps - t) / 2.0) * (-1.0 + exp(1) ^ ((eps + t) / 2.0))) * (((4.0 - 4.0 * exp(1) ^ ((3.0 * min(t1, t2)) / 2.0)) + (3.0 * exp(1) ^ ((eps + t) / 2.0)) * min(t1, t2)) + (3.0 * exp(1) ^ (eps + t)) * min(t1, t2))) / ((9.0 * (-1.0 + exp(1) ^ max(t1, t2))) * (-1.0 + exp(1) ^ min(t1, t2)))
                        else
                            if (((min(t1, t2) < max(t1, t2) && min(t1, t2) < eps + t) && min(t1, t2) > 0.0) && max(t1, t2) > 0.0) && eps + t <= max(t1, t2)
                                ((((9.0 - 4.0 * exp(1) ^ ((-1.0 / 2.0) * eps - t / 2.0)) - 9.0 * exp(1) ^ min(t1, t2)) + 4.0 * exp(1) ^ (((-eps - t) + 3.0 * min(t1, t2)) / 2.0)) + (3.0 * exp(1) ^ (eps + t)) * min(t1, t2)) / ((9.0 * (-1.0 + exp(1) ^ max(t1, t2))) * (-1.0 + exp(1) ^ min(t1, t2)))
                            else
                                if ((((((min(t1, t2) >= max(t1, t2) || eps + t <= min(t1, t2)) && (min(t1, t2) < max(t1, t2) || max(t1, t2) > 0.0)) && min(t1, t2) > 0.0) && max(t1, t2) + min(t1, t2) > 0.0) && eps + t > 0.0) && eps + t <= max(t1, t2)) && eps + t <= max(t1, t2) + min(t1, t2)
                                    ((9.0 - 4.0 * exp(1) ^ ((-1.0 / 2.0) * eps - t / 2.0)) + exp(1) ^ (eps + t) * ((-5.0 + 3.0 * eps) + 3.0t)) / ((9.0 * (-1.0 + exp(1) ^ max(t1, t2))) * (-1.0 + exp(1) ^ min(t1, t2)))
                                else
                                    if ((((min(t1, t2) < max(t1, t2) && min(t1, t2) < eps + t) && max(t1, t2) < eps + t) && min(t1, t2) > 0.0) && max(t1, t2) > 0.0) && eps + t <= max(t1, t2) + min(t1, t2)
                                        (exp(1) ^ ((-eps - t) / 2.0) * ((((((-4.0 + 9.0 * exp(1) ^ ((eps + t) / 2.0)) + 4.0 * exp(1) ^ ((3.0 * max(t1, t2)) / 2.0)) - 9.0 * exp(1) ^ (((eps + t) + 2.0 * max(t1, t2)) / 2.0)) + 4.0 * exp(1) ^ ((3.0 * min(t1, t2)) / 2.0)) - 9.0 * exp(1) ^ (((eps + t) + 2.0 * min(t1, t2)) / 2.0)) + exp(1) ^ ((3.0 * (eps + t)) / 2.0) * ((((5.0 - 3.0 * eps) - 3.0t) + 3.0 * max(t1, t2)) + 3.0 * min(t1, t2)))) / ((9.0 * (-1.0 + exp(1) ^ max(t1, t2))) * (-1.0 + exp(1) ^ min(t1, t2)))
                                    else
                                        if (((max(t1, t2) < eps + t && min(t1, t2) > 0.0) && max(t1, t2) > 0.0) && max(t1, t2) <= min(t1, t2)) && eps + t <= max(t1, t2) + min(t1, t2)
                                            (exp(1) ^ (((-eps - t) - max(t1, t2)) / 2.0) * ((((((((((((((((4.0 * exp(1) ^ (max(t1, t2) / 2.0) - 4.0 * exp(1) ^ ((3.0 * max(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ (2.0 * max(t1, t2))) + 4.0 * exp(1) ^ (3.0 * max(t1, t2))) - 9.0 * exp(1) ^ (((eps + t) + max(t1, t2)) / 2.0)) + 4.0 * exp(1) ^ (((eps + t) + 2.0 * max(t1, t2)) / 2.0)) + 4.0 * exp(1) ^ ((3.0 * (max(t1, t2) + min(t1, t2))) / 2.0)) - 4.0 * exp(1) ^ (((eps + t) + 2.0 * min(t1, t2)) / 2.0)) + 9.0 * exp(1) ^ ((((eps + t) + max(t1, t2)) + 2.0 * min(t1, t2)) / 2.0)) + 4.0 * exp(1) ^ (((eps + t) + 3.0 * min(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ ((max(t1, t2) + 3.0 * min(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ ((((eps + t) + 2.0 * max(t1, t2)) + 3.0 * min(t1, t2)) / 2.0)) + exp(1) ^ ((((eps + t) + 3.0 * max(t1, t2)) + 2.0 * min(t1, t2)) / 2.0) * (-5.0 + 3.0 * max(t1, t2))) + exp(1) ^ (((3.0 * eps + 3.0t) + max(t1, t2)) / 2.0) * ((((-5.0 + 3.0 * eps) + 3.0t) - 3.0 * max(t1, t2)) - 3.0 * min(t1, t2))) - (3.0 * exp(1) ^ (((eps + t) + 5.0 * max(t1, t2)) / 2.0)) * (3.0 + min(t1, t2))) + exp(1) ^ (((eps + t) + 3.0 * max(t1, t2)) / 2.0) * ((14.0 - 3.0 * max(t1, t2)) + 3.0 * min(t1, t2))) + exp(1) ^ ((3.0 * ((eps + t) + max(t1, t2))) / 2.0) * ((((5.0 - 3.0 * eps) - 3.0t) + 3.0 * max(t1, t2)) + 3.0 * min(t1, t2)))) / ((9.0 * (-1.0 + exp(1) ^ max(t1, t2)) ^ 2.0) * (-1.0 + exp(1) ^ min(t1, t2)))
                                        else
                                            if ((min(t1, t2) < 0.0 && eps + t < min(t1, t2)) && eps + t <= 0.0) && (max(t1, t2) + min(t1, t2) == 0.0 || max(t1, t2) + min(t1, t2) >= 0.0 && eps + t <= max(t1, t2) + min(t1, t2))
                                                ((-1.0 + coth(max(t1, t2) / 2.0)) * (3.0 * min(t1, t2) - (4.0 * sech(min(t1, t2) / 4.0)) * sinh((3.0 * min(t1, t2)) / 4.0))) / 18.0
                                            else
                                                if ((min(t1, t2) > 0.0 && max(t1, t2) > 0.0) && min(t1, t2) < max(t1, t2)) && max(t1, t2) + min(t1, t2) < eps + t
                                                    (exp(1) ^ ((-eps - t) / 2.0) * ((((((((((((-4.0 + 9.0 * exp(1) ^ ((eps + t) / 2.0)) - 4.0 * exp(1) ^ (max(t1, t2) / 2.0)) - 4.0 * exp(1) ^ max(t1, t2)) + 9.0 * exp(1) ^ (((eps + t) + max(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ (max(t1, t2) + min(t1, t2) / 2.0)) - 4.0 * exp(1) ^ (min(t1, t2) / 2.0)) - 4.0 * exp(1) ^ min(t1, t2)) + 9.0 * exp(1) ^ (((eps + t) + min(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ (max(t1, t2) / 2.0 + min(t1, t2))) - 4.0 * exp(1) ^ ((max(t1, t2) + min(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ (max(t1, t2) + min(t1, t2))) + 9.0 * exp(1) ^ ((((eps + t) + max(t1, t2)) + min(t1, t2)) / 2.0))) / ((9.0 * (1.0 + exp(1) ^ (max(t1, t2) / 2.0))) * (1.0 + exp(1) ^ (min(t1, t2) / 2.0)))
                                                else
                                                    if (max(t1, t2) + min(t1, t2) > 0.0 && eps + t > max(t1, t2) + min(t1, t2)) && (min(t1, t2) == 0.0 || min(t1, t2) <= 0.0 && eps + t >= 0.0)
                                                        (exp(1) ^ (((-eps - t) - min(t1, t2)) / 2.0) * (((((((-4.0 * exp(1) ^ (((eps + t) + 2.0 * max(t1, t2)) / 2.0) - 4.0 * exp(1) ^ (min(t1, t2) / 2.0)) + 4.0 * exp(1) ^ (2.0 * min(t1, t2))) + 4.0 * exp(1) ^ ((3.0 * max(t1, t2) + min(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ ((3.0 * max(t1, t2)) / 2.0 + 2.0 * min(t1, t2))) - 4.0 * exp(1) ^ (((eps + t) + 4.0 * min(t1, t2)) / 2.0)) + exp(1) ^ (((eps + t) + min(t1, t2)) / 2.0) * (4.0 - 3.0 * min(t1, t2))) + exp(1) ^ ((((eps + t) + 2.0 * max(t1, t2)) + 3.0 * min(t1, t2)) / 2.0) * (4.0 + 3.0 * min(t1, t2)))) / ((9.0 * (-1.0 + exp(1) ^ max(t1, t2))) * (-1.0 + exp(1) ^ min(t1, t2)))
                                                    else
                                                        if ((min(t1, t2) > 0.0 && max(t1, t2) > 0.0) && max(t1, t2) <= min(t1, t2)) && max(t1, t2) + min(t1, t2) < eps + t
                                                            (exp(1) ^ (((-eps - t) - max(t1, t2)) / 2.0) * (((((((((((((((((4.0 * exp(1) ^ (max(t1, t2) / 2.0) - 4.0 * exp(1) ^ ((3.0 * max(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ (2.0 * max(t1, t2))) + 4.0 * exp(1) ^ (3.0 * max(t1, t2))) - 9.0 * exp(1) ^ (((eps + t) + max(t1, t2)) / 2.0)) + 4.0 * exp(1) ^ (((eps + t) + 2.0 * max(t1, t2)) / 2.0)) + 4.0 * exp(1) ^ ((3.0 * (max(t1, t2) + min(t1, t2))) / 2.0)) + 4.0 * exp(1) ^ (2.0 * max(t1, t2) + (3.0 * min(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ (3.0 * max(t1, t2) + (3.0 * min(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ (((eps + t) + 2.0 * min(t1, t2)) / 2.0)) + 9.0 * exp(1) ^ ((((eps + t) + max(t1, t2)) + 2.0 * min(t1, t2)) / 2.0)) + 9.0 * exp(1) ^ ((((eps + t) + 5.0 * max(t1, t2)) + 2.0 * min(t1, t2)) / 2.0)) + 4.0 * exp(1) ^ (((eps + t) + 3.0 * min(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ ((max(t1, t2) + 3.0 * min(t1, t2)) / 2.0)) - 4.0 * exp(1) ^ ((((eps + t) + 2.0 * max(t1, t2)) + 3.0 * min(t1, t2)) / 2.0)) + exp(1) ^ ((((eps + t) + 3.0 * max(t1, t2)) + 2.0 * min(t1, t2)) / 2.0) * (-14.0 + 3.0 * max(t1, t2))) - (3.0 * exp(1) ^ (((eps + t) + 5.0 * max(t1, t2)) / 2.0)) * (3.0 + min(t1, t2))) + exp(1) ^ (((eps + t) + 3.0 * max(t1, t2)) / 2.0) * ((14.0 - 3.0 * max(t1, t2)) + 3.0 * min(t1, t2)))) / ((9.0 * (-1.0 + exp(1) ^ max(t1, t2)) ^ 2.0) * (-1.0 + exp(1) ^ min(t1, t2)))
                                                        else
                                                            if max(t1, t2) < 0.0 && (min(t1, t2) == 0.0 && eps + t <= max(t1, t2) + min(t1, t2) || (min(t1, t2) >= 0.0 && max(t1, t2) + min(t1, t2) < 0.0) && eps + t <= max(t1, t2)) || max(t1, t2) + min(t1, t2) < 0.0 && (min(t1, t2) <= 0.0 && ((eps + t == max(t1, t2) + min(t1, t2) && eps + t > min(t1, t2)) && eps + t <= 0.0 || max(t1, t2) <= 0.0 && eps + t <= max(t1, t2) + min(t1, t2)) || ((min(t1, t2) > max(t1, t2) && max(t1, t2) <= 0.0) && eps + t <= 0.0) && eps + t <= max(t1, t2) + min(t1, t2))
                                                                (((2.0 * (1.0 + 2.0 * cosh(max(t1, t2) / 2.0))) * (1.0 + 2.0 * cosh(min(t1, t2) / 2.0))) * (tanh(max(t1, t2) / 4.0) + tanh(min(t1, t2) / 4.0))) / 9.0
                                                            else
                                                                if ((min(t1, t2) < 0.0 && max(t1, t2) > 0.0) && max(t1, t2) + min(t1, t2) < 0.0) && eps + t <= min(t1, t2)
                                                                    (((((((((4.0 + 4.0 * exp(1) ^ (max(t1, t2) / 2.0)) - 4.0 * exp(1) ^ (max(t1, t2) + min(t1, t2) / 2.0)) - 4.0 * exp(1) ^ (min(t1, t2) / 2.0)) + 4.0 * exp(1) ^ (2.0 * min(t1, t2))) - 4.0 * exp(1) ^ ((max(t1, t2) + min(t1, t2)) / 2.0)) + 4.0 * exp(1) ^ (max(t1, t2) / 2.0 + 2.0 * min(t1, t2))) + 4.0 * exp(1) ^ (max(t1, t2) + 2.0 * min(t1, t2))) - exp(1) ^ ((3.0 * min(t1, t2)) / 2.0) * (4.0 + 3.0 * min(t1, t2))) - exp(1) ^ ((max(t1, t2) + 3.0 * min(t1, t2)) / 2.0) * (4.0 + 3.0 * min(t1, t2))) / (((9.0 * exp(1) ^ (min(t1, t2) / 2.0)) * (1.0 + exp(1) ^ (max(t1, t2) / 2.0))) * (-1.0 + exp(1) ^ min(t1, t2)))
                                                                else
                                                                    if ((((min(t1, t2) < 0.0 && max(t1, t2) + min(t1, t2) < 0.0) && eps + t > min(t1, t2)) && eps + t < max(t1, t2) + min(t1, t2)) && max(t1, t2) > 0.0) && eps + t <= 0.0
                                                                        ((((((((4.0 - 4.0 * exp(1) ^ ((-1.0 / 2.0) * eps - t / 2.0)) - 4.0 * exp(1) ^ ((3.0 * max(t1, t2)) / 2.0)) + 4.0 * exp(1) ^ (max(t1, t2) - min(t1, t2) / 2.0)) - 4.0 * exp(1) ^ ((3.0 * min(t1, t2)) / 2.0)) + 4.0 * exp(1) ^ ((3.0 * (max(t1, t2) + min(t1, t2))) / 2.0)) + 4.0 * exp(1) ^ (((-eps - t) + 3.0 * min(t1, t2)) / 2.0)) + (3.0 * exp(1) ^ (eps + t)) * min(t1, t2)) - exp(1) ^ (max(t1, t2) + min(t1, t2)) * (4.0 + 3.0 * min(t1, t2))) / ((9.0 * (-1.0 + exp(1) ^ max(t1, t2))) * (-1.0 + exp(1) ^ min(t1, t2)))
                                                                    else
                                                                        0.0
                                                                    end
                                                                end
                                                            end
                                                        end
                                                    end
                                                end
                                            end
                                        end
                                    end
                                end
                            end
                        end
                    end)) / (2.0 * eps)
else
    if !ismajor
        (exp(1) ^ ((-3.0 * t - t1) - t2) * (9.0 + exp(1) ^ ((5.0t) / 2.0))) / 15.0
    else
        0.0
    end
end
end
