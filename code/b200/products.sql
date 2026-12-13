SELECT left(s.value,110) AS kernel, count(*) AS launches, sum(k."end"-k.start) AS ns
FROM CUPTI_ACTIVITY_KIND_KERNEL k
JOIN StringIds s ON s.id=k.demangledName
JOIN CUPTI_ACTIVITY_KIND_RUNTIME r ON k.correlationId=r.correlationId
JOIN NVTX_EVENTS t ON r.globalTid=t.globalTid AND r.start BETWEEN t.start AND t."end"
WHERE t.text='ECP products'
GROUP BY 1 ORDER BY ns DESC LIMIT 25
