#!/usr/bin/env python3
"""Platform annotation 로더 테스트"""

from app.core.mapping import load_platform_annotation, build_probe_to_symbol_map

# 파일 로드
with open('app/utils/GPL6244-17930 (1).txt', 'rb') as f:
    content = f.read()

df = load_platform_annotation('GPL6244-17930 (1).txt', content)

print(f"Shape: {df.shape}")
print(f"Columns: {list(df.columns)}")
print(f"'ID' in columns: {'ID' in df.columns}")

# Probe to Symbol 매핑 테스트
try:
    probe_to_symbol = build_probe_to_symbol_map(df)
    print(f"\nProbe to Symbol mapping: {len(probe_to_symbol)} entries")
    print(f"Sample mappings: {list(probe_to_symbol.items())[:5]}")
except Exception as e:
    print(f"\nError: {e}")
