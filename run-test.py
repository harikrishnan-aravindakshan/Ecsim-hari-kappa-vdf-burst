#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Mar 18 19:07:40 2025

@author: harikrishnanaravindakshan
"""

import re

kappa = 20000  # Test value
original_file = "DH6-kappa.inp"
new_file_name = f"DH6-kappa_{kappa}_test.inp"

# Read the original file
with open(original_file, 'r') as f:
    content = f.read()

# Print original K_Kappa line
print("Original K_Kappa line:")
for line in content.split('\n'):
    if "K_Kappa" in line:
        print(f"'{line}'")
        break

# Try both replacement methods
# Method 1: String replacement
content_method1 = content.replace("K_Kappa         = 3     3       3       3", 
                              f"K_Kappa         = {kappa}     {kappa}       {kappa}       {kappa}")

# Method 2: Regular expression
content_method2 = re.sub(r'K_Kappa\s*=\s*\d+\s+\d+\s+\d+\s+\d+', 
                     f'K_Kappa         = {kappa}     {kappa}       {kappa}       {kappa}', 
                     content)

# Check results
print("\nAfter string replacement:")
for line in content_method1.split('\n'):
    if "K_Kappa" in line:
        print(f"'{line}'")
        break

print("\nAfter regex replacement:")
for line in content_method2.split('\n'):
    if "K_Kappa" in line:
        print(f"'{line}'")
        break

# Write to test file
with open(new_file_name, 'w') as f:
    f.write(content_method2)  # Use the regex method

print(f"\nTest file written to {new_file_name}")