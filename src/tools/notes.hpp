#pragma once
#include "scene.hpp"

// Keep the explanation beside the film, never over the particles.
inline void writeNotes(const Scene& scene, NSURL* movie) {
    auto d=scene.data;
    auto result=readJSON(scene.cache);
    NSString* title;
    NSString* description;
    if (scene.custom) {
        int l=std::abs(scene.kappa)-(scene.kappa<0);
        title=[NSString stringWithFormat:@"%u%c — j = %d/2, mⱼ = %d/2",scene.principal,"spdfghi"[l],2*std::abs(scene.kappa)-1,scene.twiceMj];
        description=scene.principal==7 && scene.kappa==-7 && std::abs(scene.twiceMj)==5
            ? @"Look for bands around the cloud, like lines of latitude on a globe. The electron is more likely to be found in some directions than in others, even at the same distance from the nucleus. The darker gaps mark directions where the chance of finding it falls sharply.\n\nThe cut shows how far each band reaches inwards. As the camera turns towards the pole, you look down on the bands as nested rings. They all belong to a single electron state. The letter i denotes orbital angular momentum ℓ = 6."
            : @"This view combines both radial components of a relativistic hydrogen state. The camera sees the sum over electron spin, not a trajectory.";
    } else switch (scene.principal) {
        case 2:
            title=@"2s₁/₂ — two shells, cut open";
            description=@"Look for a dark ring around the bright centre. At about two bohr from the nucleus, the chance of finding the electron in a small volume falls almost to zero. Further out it rises again. Both regions belong to the same electron.\n\nThe ring is a cross-section of a nearly empty spherical layer. With the atom left whole, the outer shell would hide the inner one.";
            break;
        case 3:
            title=@"3d₃/₂ — looking down the axis";
            description=@"At the start, look for the bright patch above the nucleus, exposed by the cut. A matching one is hidden inside the uncut lower half. As the camera turns to look down the axis, the floor of the cut comes into view and shows the density around the equator.\n\nIn this 3d state (mⱼ = 1/2), the electron is more likely to be found towards the poles than around the equator. The familiar four-leaf clover in orbital diagrams represents a different choice of angular state.";
            break;
        case 4:
            title=@"4f₇/₂ — an equatorial ring";
            description=@"The band in the opening view is a ring seen edge-on, with its upper front cut away. The two bright patches are the cut ends. As the camera turns, you can see the space in the middle. Looking straight through that space takes you along the axis, where this state has very little electron density.\n\nIn this 4f state (mⱼ = 7/2), most of the probability lies near the equator. The ring tells you where repeated measurements would tend to find the electron. It gives no path for the electron to follow.";
            break;
        default:
            title=scene.twoP ? @"2p — two lobes seen end-on" : @"1s — the ground state";
            description=scene.twoP ? @"Watch the gap between the two halves of the cloud. The camera turns through 90° until you are looking straight down on one half, with the other behind it. Where the upper half has been cut away, you can see past it to the lower one.\n\nThe gap is a flat plane through the nucleus. In this 2p state (m = 0), the electron’s wavefunction changes sign across that plane. It passes through zero there, so the probability density is zero too."
                : @"Imagine measuring the position of the electron in many hydrogen atoms, all prepared in their lowest-energy state. Plotting one dot for each result would build up a cloud like this one. The camera moves closer while the cloud stays the same size.\n\nThe dots are most tightly packed near the proton. Yet the most likely distance from the proton is one bohr. A thin spherical shell further out has more room in it, so it can contain more dots even where they are less densely packed. This balance gives the 1s state its characteristic size.";
    }
    NSString* method=scene.principal ? @"Numerical Dirac equation" : @"Analytic Schrödinger equation";
    double binding=scene.principal ? [result[@"binding_eV"] doubleValue] : -[result[@"energy_Ha"] doubleValue]*27.211386245981;
    NSString* style=d[@"dot_style"] ? @"large dots" : @"dense dots";
    NSString* slice=d[@"slice_thickness_bohr"] ? [NSString stringWithFormat:@" Only a central slab %@ bohr thick is shown.",d[@"slice_thickness_bohr"]] : @"";
    auto format=[[NSNumberFormatter alloc] init];
    format.locale=[NSLocale localeWithLocaleIdentifier:@"en_US"];
    format.numberStyle=NSNumberFormatterDecimalStyle;
    NSString* count=[format stringFromNumber:d[@"dots"]];
    auto note=[NSString stringWithFormat:@"# Hydrogen %@ (%@)\n\n%@%@\n\n"
        @"## Reading the calculation\n\n**Scale:** %@ → %@ bohr across (1 bohr ≈ 0.0529 nm).\n\n"
        @"**Model:** %@, fixed point proton. The binding energy, %.6f eV, is the energy needed to remove the electron from this state.\n\n"
        @"**Grid check:** We recalculated the density on a finer grid and averaged it over directions at each radius. The largest change was %.2g bohr⁻³.\n\n[Play the video](%@)\n",
        title,style,description,slice,d[@"start_width_bohr"],d[@"end_width_bohr"],method,binding,
        [result[@"max_coarse_difference_bohr_minus3"] doubleValue],movie.lastPathComponent];
    if (scene.orbital) {
        int n=[result[@"n"] intValue];
        bool reference=n==4 && scene.l==3 && scene.m==1;
        note=[NSString stringWithFormat:@"# Hydrogen %d%c, m = %@%d — once around the atom\n\n"
            @"The camera circles one hydrogen atom%@.\n\n"
            @"%@## Reading the calculation\n\n**Scale:** %@ bohr across (1 bohr ≈ 0.0529 nm).\n\n"
            @"**Model:** Exact Schrödinger solution for a fixed point proton, without spin or relativity. The energy is %.6f hartree. States with +m and −m look identical.\n\n"
            @"**Grid check:** Halving the radial grid changed the direction-averaged density by at most %.2g bohr⁻³.\n\n[Play the video](%@)\n",
            n,"spdfghi"[scene.l],scene.m ? @"±" : @"",scene.m,
            d[@"orbit_degrees"] ? [NSString stringWithFormat:@" through %@°",d[@"orbit_degrees"]] : @"",
            reference ? @"Watch the two bright patches at the top. They are the cut ends of one hollow ring of density. Below them a wider ring circles the equator, and a copy of the upper ring sits underneath, inside the uncut half. The dark gaps between them are cones where the electron is never found.\n\n" : @"",
            d[@"start_width_bohr"],[result[@"energy_Ha"] doubleValue],[result[@"max_coarse_difference_bohr_minus3"] doubleValue],movie.lastPathComponent];
    }
    if (scene.helium) {
        note=[NSString stringWithFormat:@"# Helium — where is the other electron? (%@)\n\n"
            @"Helium has two electrons. If you looked at all the possible positions of either one, the cloud would look the same in every direction. What changes if you already know where one of them is?\n\nImagine finding the first electron 0.8 bohr below the nucleus in the opening view. We leave it out of the picture. The %@ dots show where you might find the second electron. Both electrons carry negative charge, so they repel each other. The second electron can still be on the same side, but its average position shifts %.3f bohr in the opposite direction.\n\nWatch for that slight imbalance as the camera turns through 180°. It reverses on screen because you are seeing the same cloud from the other side.\n\n## Reading the calculation\n\n"
            @"The view narrows from %@ to %@ bohr across (1 bohr ≈ 0.0529 nm).\n\nThe Hylleraas calculation accounts explicitly for the distance between the two electrons. With 525 terms it gives a ground-state energy of %.12f hartree for a fixed nucleus without relativistic corrections. Increasing the expansion from 372 to 525 terms changed the energy by %.2g hartree. Refining the expansion and the sampling grid changed the mean displacement by %.2g bohr.\n\n[Play the video](%@)\n",
            style,count,-[result[@"mean_y"] doubleValue],d[@"start_width_bohr"],d[@"end_width_bohr"],[result[@"energy_Ha"] doubleValue],
            [result[@"delta_Ha"] doubleValue],[result[@"delta_y"] doubleValue],movie.lastPathComponent];
    }
    if (scene.tritium) {
        note=[NSString stringWithFormat:@"# Tritium → helium-3: the electron responds (%@)\n\n"
            @"A neutron in the tritium nucleus has just turned into a proton. The nucleus now has two protons instead of one, so it attracts the original electron twice as strongly at any given distance. The change happens so quickly that the electron cloud initially has its old shape.\n\nWatch the cloud draw in towards the nucleus and spread out again. The camera stays still. The view spans %@ bohr (1 bohr ≈ 0.0529 nm), and the whole sequence covers just 387 attoseconds, enough time for light to travel about 116 nanometres in a vacuum.\n\n"
            @"The %@ dots follow the changing distribution. Imagine drawing a sphere around the nucleus that contains half the dots. As the cloud contracts, that sphere shrinks. Each dot keeps its place in the ordering from nearest to furthest, so its path does not trace the flight of an electron.\n\n## Why the cloud changes shape\n\nThe original state is a superposition of waves with different energies in the helium ion. As the waves fall in and out of step, they reinforce one another at different distances. The chances of measuring each energy stay constant: %.4f%% for the lowest state (1s) and %.4f%% for the next s state (2s).\n\n"
            @"The sudden approximation treats the charge change as instantaneous. The calculation omits nuclear recoil and the beta electron emitted in the decay. In a 240-bohr finite-element box, doubling the grid resolution changed the median distance by at most %.3g bohr. The largest drift in any energy probability was %.2g.\n\n[Play the video](%@)\n",
            style,d[@"start_width_bohr"],count,100*[result[@"ground"] doubleValue],100*[result[@"second"] doubleValue],
            [result[@"median_delta"] doubleValue],[result[@"max_drift"] doubleValue],movie.lastPathComponent];
    }
    if (scene.comparison) {
        NSDictionary *a=result[@"left"], *b=result[@"right"];
        double ratio=[b[@"mean_bohr"] doubleValue]/[a[@"mean_bohr"] doubleValue];
        note=[NSString stringWithFormat:@"# Uranium-238 with one electron — 1s contraction (%@)\n\n"
            @"Imagine removing all but one of uranium’s 92 electrons. The remaining electron feels the attraction of all 92 protons without any other electrons to shield it. Close to such a highly charged nucleus, the effects of relativity become large enough to see in the shape of the cloud.\n\nOn the left, the Schrödinger equation predicts that it takes %.3f keV to remove the electron. On the right, the Dirac equation includes special relativity and gives %.3f keV. Look at how tightly the dots cluster around the centre on the right. The electron’s mean distance from the nucleus is %.1f%% smaller. Both cameras zoom in together on stationary clouds.\n\n## Reading the comparison\n\n"
            @"Each panel uses %@ samples of one electron’s position and the same logarithmic colour scale. The width of each view changes from %@/92 to %@/92 bohr (1 bohr ≈ 0.0529 nm). Both models treat the nucleus as a fixed sphere of uniform charge with a root-mean-square charge radius of 5.8571 fm. They omit nuclear recoil and quantum electrodynamic corrections.\n\n"
            @"Doubling the grid resolution changed the binding energy by %.2g eV on the left and %.2g eV on the right. This checks the numerical calculation within each model. It does not measure the effect of the physics left out.\n\n[Play the video](%@)\n",
            style,[a[@"binding_eV"] doubleValue]/1000,[b[@"binding_eV"] doubleValue]/1000,100*(1-ratio),count,
            d[@"start_width_bohr"],d[@"end_width_bohr"],[a[@"delta_eV"] doubleValue],[b[@"delta_eV"] doubleValue],movie.lastPathComponent];
    }
    NSURL* path=[movie.URLByDeletingPathExtension URLByAppendingPathExtension:@"md"];
    NSError* error=nil;
    if (![note writeToURL:path atomically:YES encoding:NSUTF8StringEncoding error:&error])
        throw std::runtime_error(error.localizedDescription.UTF8String);
}
