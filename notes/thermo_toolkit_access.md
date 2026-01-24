# thermo_toolkit access attempt

Attempts to access the GitHub repository from this environment failed due to a 403 CONNECT tunnel response.

## Commands run

```
git clone https://github.com/chr218/thermo_toolkit thermo_toolkit
```

Result:

```
Cloning into 'thermo_toolkit'...
fatal: unable to access 'https://github.com/chr218/thermo_toolkit/': CONNECT tunnel failed, response 403
```

```
curl -I https://github.com/chr218/thermo_toolkit
```

Result:

```
curl: (56) CONNECT tunnel failed, response 403
HTTP/1.1 403 Forbidden
```
