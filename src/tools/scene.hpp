#pragma once
#import <Foundation/Foundation.h>
#include <stdexcept>
#include <cmath>
#include <string>

inline NSDictionary* readJSON(NSString* path) {
    NSData* data = [NSData dataWithContentsOfFile:path];
    id obj = data ? [NSJSONSerialization JSONObjectWithData:data options:0 error:nil] : nil;
    if (![obj isKindOfClass:NSDictionary.class])
        throw std::runtime_error("Missing or invalid JSON: " + std::string(path.UTF8String));
    return obj;
}

inline unsigned number(NSDictionary* d, NSString* key, unsigned max) {
    id value = d[key];
    if ([value isKindOfClass:NSNumber.class]) {
        double n = [value doubleValue];
        if (n >= 1 && n <= max && n == std::floor(n)) return unsigned(n);
    }
    throw std::runtime_error("Invalid positive integer: " + std::string(key.UTF8String));
}

struct Scene {
    NSDictionary* data;
    NSString* cache;
    unsigned intervals=0,water=0;
    bool twoP;
    unsigned principal=0, angularMode=0, radius=0;
    int kappa=0, twiceMj=1;
    bool custom=false, comparison=false, tritium=false, helium=false;
    bool orbital=false; // Schrödinger |n l m>
    int l=0, m=0;
    NSString* version;
    explicit Scene(const char* path) : data(readJSON(@(path))) {
        if ([@"water_validation" isEqual:data[@"system"]]) {
            water=number(data,@"order",3);
            if(water<2) throw std::invalid_argument("Water order must be 2 or 3");
            cache=[NSString stringWithFormat:@"cache/water-%ub.json",water];
            version=@"cluster-vector-v1";
            twoP=false;
            return;
        }
        intervals=number(data,@"intervals",1048576);
        twoP = [@"hydrogen_2p" isEqual:data[@"system"]];
        if (intervals<1024) throw std::runtime_error("Expected at least 1024 radial intervals");
        if ([@"helium_conditional" isEqual:data[@"system"]]) {
            if (intervals>4096) throw std::invalid_argument("Maximum 4096 helium intervals");
            helium=true; angularMode=11; version=@"he-conditional-v1";
        } else if ([@"tritium_jump" isEqual:data[@"system"]]) {
            tritium=true;
            version=[NSString stringWithFormat:@"tritium-v1-%u",number(data,@"frames",1200)];
        } else if ([@"uranium_1s_comparison" isEqual:data[@"system"]]) {
            comparison=true;
            version=@"u238-comparison-v1";
        } else if ([@"hydrogen_dirac" isEqual:data[@"system"]]) {
            custom=true;
            principal=number(data,@"n",7);
            auto signedInteger=[&](NSString* key,int bound) {
                id input=data[key];
                if (![input isKindOfClass:NSNumber.class] || std::abs([input doubleValue])>bound ||
                    [input doubleValue]!=[input intValue]) throw std::invalid_argument("Invalid angular quantum number");
                return [input intValue];
            };
            kappa=signedInteger(@"kappa",7);
            twiceMj=signedInteger(@"twice_mj",13);
            if (!kappa || std::abs(kappa)+(kappa>0)>principal || twiceMj%2==0 || std::abs(twiceMj)>=2*std::abs(kappa))
                throw std::invalid_argument("Forbidden n, kappa or twice_mj");
            radius=principal<=2 ? 48 : 40*principal;
            angularMode=principal+3;
            version=[NSString stringWithFormat:@"dirac-n%u-k%d-m%d-v1",principal,kappa,twiceMj];
        } else if ([@"hydrogen_orbital" isEqual:data[@"system"]]) {
            orbital=true;
            int n=number(data,@"n",7);
            auto quantum=[&](NSString* key,int bound) { // zero is allowed
                id input=data[key];
                if (![input isKindOfClass:NSNumber.class] || [input doubleValue]!=[input intValue] ||
                    [input intValue]<0 || [input intValue]>bound) throw std::invalid_argument("Need 0<=l<n and 0<=m<=l");
                return [input intValue];
            };
            l=quantum(@"l",n-1);
            m=quantum(@"m",l);
            angularMode=2;
            version=[NSString stringWithFormat:@"orbital-n%d-l%d-m%d-v1",n,l,m];
        } else if ([@"hydrogen_2s_dirac" isEqual:data[@"system"]]) {
            principal=2; kappa=-1; radius=48; version=@"2s-dirac-v1";
        } else if ([@"hydrogen_3d_dirac" isEqual:data[@"system"]]) {
            principal=3; kappa=2; radius=80; angularMode=2; version=@"3d-dirac-v2";
        } else if ([@"hydrogen_4f_dirac" isEqual:data[@"system"]]) {
            principal=4; kappa=-4; radius=128; angularMode=3; twiceMj=7; version=@"4f-dirac-v2";
        } else if (twoP || [@"hydrogen_1s" isEqual:data[@"system"]]) {
            angularMode=twoP ? 1 : 0;
            version=twoP ? @"2p-v1" : @"1s-v2";
        } else throw std::runtime_error("Unsupported hydrogen state");
        cache = [NSString stringWithFormat:@"cache/%@-%u.json",version,intervals];
    }
};
